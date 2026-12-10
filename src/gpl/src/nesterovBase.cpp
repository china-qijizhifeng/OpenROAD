// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2018-2025, The OpenROAD Authors

#include "nesterovBase.h"

#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "backendContext.h"
#include "boost/polygon/polygon.hpp"
#include "boost/random/normal_distribution.hpp"
#include "boost/random/uniform_int_distribution.hpp"
#include "densityGradientBackend.h"
#include "fft.h"
#include "gpl/Replace.h"
#include "hpwlBackend.h"
#include "ioPinBase.h"
#include "nesterovPlace.h"
#include "odb/db.h"
#include "omp.h"
#include "placerBase.h"
#include "point.h"
#include "utl/Logger.h"
#include "wirelengthGradientBackend.h"

// Plain-C++ PIMPL headers (no Kokkos) — included unconditionally so the
// unique_ptr<DeviceState> / unique_ptr<NesterovDeviceContext> member
// destructors see a complete type on CPU-only builds (without --config=gpu).
#include "gpu/deviceState.h"
#include "gpu/nesterovDeviceContext.h"
#include "gpu/regionDensityField.h"
#ifdef ENABLE_GPU
#include "gpu/gpuRuntime.h"
#endif

#define REPLACE_SQRT2 1.414213562373095048801L

namespace gpl {

// Defined out-of-line so the std::unique_ptr<DeviceState> member can be
// destroyed where DeviceState is a complete type (the gpu/deviceState.h
// include above) without leaking that include into nesterovBase.h.
NesterovBaseCommon::~NesterovBaseCommon() = default;

using odb::dbBlock;
using utl::GPL;

static float calculateBiVariateNormalCDF(biNormalParameters i);

static int64_t getOverlapArea(SoaRef<Bin> bin,
                              SoaRef<Instance> inst,
                              int dbu_per_micron);

static float getDistance(const PointColumns& a,
                         const PointColumns& b,
                         PointColumns& scratch,
                         int threads);

static float getSecondNorm(const PointColumns& a);

// Note that
// int64_t is ideal in the following function, but
// runtime is doubled compared with float.
//
// Choose to use "float" only in the following functions
#ifdef ENABLE_GPU
static float getOverlapDensityArea(const Bin& bin, SoaRef<GCell> cell);
#endif

static float fastExp(float exp);

////////////////////////////////////////////////
// GCell

GCell::GCell(SoaRef<Instance> inst, std::shared_ptr<NumericStore> storage)
    : GCell(SoaRows<Instance>{inst}, std::move(storage))
{
}

GCell::GCell(const SoaRows<Instance>& insts,
             std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GCellColumns::insts>() = insts;
  updateLocations();
  data_.get<GCellColumns::kind>()
      = insts.front()->isMacro() ? CellKind::kMacro : CellKind::kStandard;
  data_.get<GCellColumns::locked>()
      = std::any_of(insts.begin(), insts.end(), [](SoaRef<Instance> inst) {
          return inst->isLocked();
        });
}

GCell::GCell(const int cx,
             const int cy,
             const int dx,
             const int dy,
             std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GCellColumns::dLx>() = data_.get<GCellColumns::lx>() = cx - dx / 2;
  data_.get<GCellColumns::dLy>() = data_.get<GCellColumns::ly>() = cy - dy / 2;
  data_.get<GCellColumns::dUx>() = data_.get<GCellColumns::ux>() = cx + dx / 2;
  data_.get<GCellColumns::dUy>() = data_.get<GCellColumns::uy>() = cy + dy / 2;
}

bool GCell::isLocked() const
{
  return data_.get<GCellColumns::locked>();
}

void GCell::lock()
{
  data_.get<GCellColumns::locked>() = isInstance();
  for (SoaRef<Instance> inst : data_.get<GCellColumns::insts>()) {
    inst->lock();
  }
}

std::string GCell::getName() const
{
  if (data_.get<GCellColumns::insts>().empty()) {
    return "fill";
  }
  std::string name
      = data_.get<GCellColumns::insts>()[0]->dbInst()->getConstName();
  if (data_.get<GCellColumns::insts>().size() > 1) {
    name += "-(Cluster)";
  }
  return name;
}

void GCell::setAllLocations(int lx, int ly, int ux, int uy)
{
  data_.get<GCellColumns::dLx>() = data_.get<GCellColumns::lx>() = lx;
  data_.get<GCellColumns::dLy>() = data_.get<GCellColumns::ly>() = ly;
  data_.get<GCellColumns::dUx>() = data_.get<GCellColumns::ux>() = ux;
  data_.get<GCellColumns::dUy>() = data_.get<GCellColumns::uy>() = uy;
}

void GCell::addGPin(SoaRef<GPin> gPin)
{
  data_.get<GCellColumns::gPins>().push_back(gPin);
}

void GCell::updateLocations()
{
  odb::Rect bbox;
  if (data_.get<GCellColumns::insts>().size() == 1) {
    SoaRef<Instance> inst = data_.get<GCellColumns::insts>()[0];
    bbox.init(inst->lx(), inst->ly(), inst->ux(), inst->uy());
  } else {
    bbox.mergeInit();
    int64_t inst_area = 0;
    for (SoaRef<Instance> inst : data_.get<GCellColumns::insts>()) {
      inst_area += inst->getArea();
      bbox.merge({inst->lx(), inst->ly(), inst->ux(), inst->uy()});
    }
    odb::Rect core_area = data_.get<GCellColumns::insts>()[0]
                              ->dbInst()
                              ->getBlock()
                              ->getCoreArea();
    const int center_x = bbox.xCenter();
    const int center_y = bbox.yCenter();
    const double aspect_ratio = core_area.dx() / (double) core_area.dy();
    const double height = std::sqrt(inst_area / aspect_ratio);
    const double width = height * aspect_ratio;
    bbox.init(center_x - (width / 2),
              center_y - (height / 2),
              center_x + (width / 2),
              center_y + (height / 2));
  }
  // density coordi has the same center points.
  data_.get<GCellColumns::dLx>() = data_.get<GCellColumns::lx>() = bbox.xMin();
  data_.get<GCellColumns::dLy>() = data_.get<GCellColumns::ly>() = bbox.yMin();
  data_.get<GCellColumns::dUx>() = data_.get<GCellColumns::ux>() = bbox.xMax();
  data_.get<GCellColumns::dUy>() = data_.get<GCellColumns::uy>() = bbox.yMax();
}

void GCell::setCenterLocation(int cx, int cy)
{
  const int halfDx = dx() / 2;
  const int halfDy = dy() / 2;

  data_.get<GCellColumns::lx>() = cx - halfDx;
  data_.get<GCellColumns::ly>() = cy - halfDy;
  data_.get<GCellColumns::ux>() = cx + halfDx;
  data_.get<GCellColumns::uy>() = cy + halfDy;

  for (auto gPin : data_.get<GCellColumns::gPins>()) {
    gPin->updateLocation(ref());
  }
}

int64_t GCell::getInflationArea() const
{
  if (isFiller()) {
    return 0;
  }
  // Instance geometry carries current master dimensions, placement padding
  // and pin-density extension. A move callback can make the GCell unpadded;
  // it must not change this reference or turn padding into congestion area.
  int64_t physical_area = data_.get<GCellColumns::insts>().front()->getArea();
  if (data_.get<GCellColumns::insts>().size() > 1) {
    const GCell physical(data_.get<GCellColumns::insts>());
    physical_area = static_cast<int64_t>(physical.dx()) * physical.dy();
  }
  return std::max<int64_t>(0,
                           static_cast<int64_t>(dx()) * dy() - physical_area);
}

// changing size and preserve center coordinates
void GCell::setSize(int dx, int dy, GCellChange change)
{
  const int centerX = cx();
  const int centerY = cy();

  data_.get<GCellColumns::lx>() = centerX - dx / 2;
  data_.get<GCellColumns::ly>() = centerY - dy / 2;
  data_.get<GCellColumns::ux>() = centerX + dx / 2;
  data_.get<GCellColumns::uy>() = centerY + dy / 2;

  data_.get<GCellColumns::change>() = change;
}

// Used for initialization
void GCell::setDensityLocation(int dLx, int dLy)
{
  data_.get<GCellColumns::dUx>()
      = dLx + (data_.get<GCellColumns::dUx>() - data_.get<GCellColumns::dLx>());
  data_.get<GCellColumns::dUy>()
      = dLy + (data_.get<GCellColumns::dUy>() - data_.get<GCellColumns::dLy>());
  data_.get<GCellColumns::dLx>() = dLx;
  data_.get<GCellColumns::dLy>() = dLy;

  // assume that density Center change the gPin coordi
  for (auto gPin : data_.get<GCellColumns::gPins>()) {
    gPin->updateDensityLocation(ref());
  }
}

// Used for updating density locations
void GCell::setDensityCenterLocation(int dCx, int dCy)
{
  const int halfDDx = dDx() / 2;
  const int halfDDy = dDy() / 2;

  data_.get<GCellColumns::dLx>() = dCx - halfDDx;
  data_.get<GCellColumns::dLy>() = dCy - halfDDy;
  data_.get<GCellColumns::dUx>() = dCx + halfDDx;
  data_.get<GCellColumns::dUy>() = dCy + halfDDy;

  // assume that density Center change the gPin coordi
  for (auto gPin : data_.get<GCellColumns::gPins>()) {
    gPin->updateDensityLocation(ref());
  }
}

// changing size and preserve center coordinates
void GCell::setDensitySize(int dDx, int dDy)
{
  const int dCenterX = dCx();
  const int dCenterY = dCy();

  data_.get<GCellColumns::dLx>() = dCenterX - dDx / 2;
  data_.get<GCellColumns::dLy>() = dCenterY - dDy / 2;
  data_.get<GCellColumns::dUx>() = dCenterX + dDx / 2;
  data_.get<GCellColumns::dUy>() = dCenterY + dDy / 2;
}

void GCell::setDensityScale(float densityScale)
{
  data_.get<GCellColumns::densityScale>() = densityScale;
}

void GCell::setGradientX(float gradientX)
{
  data_.get<GCellColumns::gradientX>() = gradientX;
}

void GCell::setGradientY(float gradientY)
{
  data_.get<GCellColumns::gradientY>() = gradientY;
}

bool GCell::contains(odb::dbInst* db_inst) const
{
  return std::any_of(
      data_.get<GCellColumns::insts>().begin(),
      data_.get<GCellColumns::insts>().end(),
      [=](SoaRef<Instance> inst) { return inst->dbInst() == db_inst; });
}

bool GCell::isInstance() const
{
  return data_.get<GCellColumns::kind>() != CellKind::kFiller;
}

bool GCell::isFiller() const
{
  return data_.get<GCellColumns::kind>() == CellKind::kFiller;
}

bool GCell::isMacroInstance() const
{
  return data_.get<GCellColumns::kind>() == CellKind::kMacro;
}

bool GCell::isStdInstance() const
{
  return data_.get<GCellColumns::kind>() == CellKind::kStandard;
}

void GCell::print(utl::Logger* logger, bool print_only_name = true) const
{
  if (!data_.get<GCellColumns::insts>().empty()) {
    logger->report("print gcell:{}",
                   data_.get<GCellColumns::insts>()[0]->dbInst()->getName());
  } else {
    logger->report("print gcell insts_ empty! (filler cell)");
  }

  if (!print_only_name) {
    logger->report("insts_ size: {}, gPins_ size: {}",
                   data_.get<GCellColumns::insts>().size(),
                   data_.get<GCellColumns::gPins>().size());
    logger->report("lx_: {} ly_: {} ux_: {} uy_: {}",
                   data_.get<GCellColumns::lx>(),
                   data_.get<GCellColumns::ly>(),
                   data_.get<GCellColumns::ux>(),
                   data_.get<GCellColumns::uy>());
    logger->report("dLx_: {} dLy_: {} dUx_: {} dUy_: {}",
                   data_.get<GCellColumns::dLx>(),
                   data_.get<GCellColumns::dLy>(),
                   data_.get<GCellColumns::dUx>(),
                   data_.get<GCellColumns::dUy>());
    logger->report("densityScale_: {} gradientX_: {} gradientY_: {}",
                   data_.get<GCellColumns::densityScale>(),
                   data_.get<GCellColumns::gradientX>(),
                   data_.get<GCellColumns::gradientY>());
  }
}

void GCell::writeAttributesToCSV(std::ostream& out) const
{
  out << "," << data_.get<GCellColumns::insts>().size() << ","
      << data_.get<GCellColumns::gPins>().size();
  out << "," << data_.get<GCellColumns::lx>() << ","
      << data_.get<GCellColumns::ly>() << "," << data_.get<GCellColumns::ux>()
      << "," << data_.get<GCellColumns::uy>();
  out << "," << data_.get<GCellColumns::dLx>() << ","
      << data_.get<GCellColumns::dLy>() << "," << data_.get<GCellColumns::dUx>()
      << "," << data_.get<GCellColumns::dUy>();
  out << "," << data_.get<GCellColumns::densityScale>() << ","
      << data_.get<GCellColumns::gradientX>() << ","
      << data_.get<GCellColumns::gradientY>();
}

////////////////////////////////////////////////
// GNet

GNet::GNet(SoaRef<Net> net, std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GNetColumns::timingWeight>() = 1;
  data_.get<GNetColumns::customWeight>() = 1;
  data_.get<GNetColumns::nets>().push_back(net);
}

GNet::GNet(const SoaRows<Net>& nets, std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GNetColumns::timingWeight>() = 1;
  data_.get<GNetColumns::customWeight>() = 1;
  data_.get<GNetColumns::nets>() = nets;
}

SoaRef<Net> GNet::getPbNet() const
{
  return *data_.get<GNetColumns::nets>().begin();
}

void GNet::setTimingWeight(float timingWeight)
{
  data_.get<GNetColumns::timingWeight>() = timingWeight;
  ++data_.storage().weight_revision;
}

void GNet::setCustomWeight(float customWeight)
{
  data_.get<GNetColumns::customWeight>() = customWeight;
  ++data_.storage().weight_revision;
}

void GNet::setPowerWeight(float powerWeight)
{
  data_.get<GNetColumns::powerWeight>() = powerWeight;
  ++data_.storage().weight_revision;
}

void GNet::addGPin(SoaRef<GPin> gPin)
{
  data_.get<GNetColumns::gPins>().push_back(gPin);
}

void GNet::updateBox()
{
  data_.get<GNetColumns::lx>() = data_.get<GNetColumns::ly>() = INT_MAX;
  data_.get<GNetColumns::ux>() = data_.get<GNetColumns::uy>() = INT_MIN;

  for (auto gPin : data_.get<GNetColumns::gPins>()) {
    data_.get<GNetColumns::lx>()
        = std::min(gPin->cx(), data_.get<GNetColumns::lx>());
    data_.get<GNetColumns::ly>()
        = std::min(gPin->cy(), data_.get<GNetColumns::ly>());
    data_.get<GNetColumns::ux>()
        = std::max(gPin->cx(), data_.get<GNetColumns::ux>());
    data_.get<GNetColumns::uy>()
        = std::max(gPin->cy(), data_.get<GNetColumns::uy>());
  }
}

void GNet::setBox(int lx, int ly, int ux, int uy)
{
  data_.get<GNetColumns::lx>() = lx;
  data_.get<GNetColumns::ly>() = ly;
  data_.get<GNetColumns::ux>() = ux;
  data_.get<GNetColumns::uy>() = uy;
}

int64_t GNet::getHpwl() const
{
  if (data_.get<GNetColumns::ux>()
      < data_.get<GNetColumns::lx>()) {  // dangling net
    return 0;
  }
  int64_t lx = data_.get<GNetColumns::lx>();
  int64_t ly = data_.get<GNetColumns::ly>();
  int64_t ux = data_.get<GNetColumns::ux>();
  int64_t uy = data_.get<GNetColumns::uy>();
  return (ux - lx) + (uy - ly);
}

void GNet::clearWaVars()
{
  data_.get<GNetColumns::waExpMinSumX>() = 0;
  data_.get<GNetColumns::waXExpMinSumX>() = 0;

  data_.get<GNetColumns::waExpMaxSumX>() = 0;
  data_.get<GNetColumns::waXExpMaxSumX>() = 0;

  data_.get<GNetColumns::waExpMinSumY>() = 0;
  data_.get<GNetColumns::waYExpMinSumY>() = 0;

  data_.get<GNetColumns::waExpMaxSumY>() = 0;
  data_.get<GNetColumns::waYExpMaxSumY>() = 0;
}

void GNet::setDontCare()
{
  data_.get<GNetColumns::isDontCare>() = true;
}

bool GNet::isDontCare() const
{
  return data_.get<GNetColumns::gPins>().empty()
         || data_.get<GNetColumns::isDontCare>();
}

void GNet::print(utl::Logger* log) const
{
  log->report("print net: {}",
              data_.get<GNetColumns::nets>()[0]->getDbNet()->getName());
  log->report("gPins_ size: {}", data_.get<GNetColumns::gPins>().size());
  log->report("nets_ size: {}", data_.get<GNetColumns::nets>().size());
  // log->report("gpl_net_: {}", pb_net->);
  log->report("lx_: {}, ly_: {}, ux_: {}, uy_: {}",
              data_.get<GNetColumns::lx>(),
              data_.get<GNetColumns::ly>(),
              data_.get<GNetColumns::ux>(),
              data_.get<GNetColumns::uy>());
  log->report("timingWeight_: {}", data_.get<GNetColumns::timingWeight>());
  log->report("customWeight_: {}", data_.get<GNetColumns::customWeight>());
  log->report("waExpMinSumX_: {}, waXExpMinSumX_: {}",
              data_.get<GNetColumns::waExpMinSumX>(),
              data_.get<GNetColumns::waXExpMinSumX>());
  log->report("waExpMaxSumX_: {}, waXExpMaxSumX_: {}",
              data_.get<GNetColumns::waExpMaxSumX>(),
              data_.get<GNetColumns::waXExpMaxSumX>());
  log->report("waExpMinSumY_: {}, waYExpMinSumY_: {}",
              data_.get<GNetColumns::waExpMinSumY>(),
              data_.get<GNetColumns::waYExpMinSumY>());
  log->report("waExpMaxSumY_: {}, waYExpMaxSumY_: {}",
              data_.get<GNetColumns::waExpMaxSumY>(),
              data_.get<GNetColumns::waYExpMaxSumY>());
  log->report("isDontCare_: {}",
              data_.get<GNetColumns::isDontCare>() ? "true" : "false");
}

////////////////////////////////////////////////
// GPin

GPin::GPin(SoaRef<Pin> pin, std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GPinColumns::waSlot>() = data_.slot();
  data_.get<GPinColumns::pins>().push_back(pin);
  data_.get<GPinColumns::cx>() = pin->cx();
  data_.get<GPinColumns::cy>() = pin->cy();
  data_.get<GPinColumns::offsetCx>() = pin->getOffsetCx();
  data_.get<GPinColumns::offsetCy>() = pin->getOffsetCy();
}

GPin::GPin(const SoaRows<Pin>& pins, std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<GPinColumns::waSlot>() = data_.slot();
  data_.get<GPinColumns::pins>() = pins;
}

SoaRef<Pin> GPin::getPbPin() const
{
  return *data_.get<GPinColumns::pins>().begin();
}

void GPin::setGCell(SoaRef<GCell> gCell)
{
  data_.get<GPinColumns::gCell>() = gCell;
}

void GPin::setGNet(SoaRef<GNet> gNet)
{
  data_.get<GPinColumns::gNet>() = gNet;
}

void GPin::setCenterLocation(int cx, int cy)
{
  data_.get<GPinColumns::cx>() = cx;
  data_.get<GPinColumns::cy>() = cy;
}

void GPin::clearWaVars()
{
  data_.storage().at<GPinColumns::hasMaxExpSumX>(
      data_.get<GPinColumns::waSlot>())
      = false;
  data_.storage().at<GPinColumns::hasMaxExpSumY>(
      data_.get<GPinColumns::waSlot>())
      = false;
  data_.storage().at<GPinColumns::hasMinExpSumX>(
      data_.get<GPinColumns::waSlot>())
      = false;
  data_.storage().at<GPinColumns::hasMinExpSumY>(
      data_.get<GPinColumns::waSlot>())
      = false;

  data_.storage().at<GPinColumns::maxExpSumX>(data_.get<GPinColumns::waSlot>())
      = data_.storage().at<GPinColumns::maxExpSumY>(
          data_.get<GPinColumns::waSlot>())
      = 0;
  data_.storage().at<GPinColumns::minExpSumX>(data_.get<GPinColumns::waSlot>())
      = data_.storage().at<GPinColumns::minExpSumY>(
          data_.get<GPinColumns::waSlot>())
      = 0;
}

void GPin::setMaxExpSumX(float maxExpSumX)
{
  data_.storage().at<GPinColumns::hasMaxExpSumX>(
      data_.get<GPinColumns::waSlot>())
      = true;
  data_.storage().at<GPinColumns::maxExpSumX>(data_.get<GPinColumns::waSlot>())
      = maxExpSumX;
}

void GPin::setMaxExpSumY(float maxExpSumY)
{
  data_.storage().at<GPinColumns::hasMaxExpSumY>(
      data_.get<GPinColumns::waSlot>())
      = true;
  data_.storage().at<GPinColumns::maxExpSumY>(data_.get<GPinColumns::waSlot>())
      = maxExpSumY;
}

void GPin::setMinExpSumX(float minExpSumX)
{
  data_.storage().at<GPinColumns::hasMinExpSumX>(
      data_.get<GPinColumns::waSlot>())
      = true;
  data_.storage().at<GPinColumns::minExpSumX>(data_.get<GPinColumns::waSlot>())
      = minExpSumX;
}

void GPin::setMinExpSumY(float minExpSumY)
{
  data_.storage().at<GPinColumns::hasMinExpSumY>(
      data_.get<GPinColumns::waSlot>())
      = true;
  data_.storage().at<GPinColumns::minExpSumY>(data_.get<GPinColumns::waSlot>())
      = minExpSumY;
}

void GPin::updateLocation(SoaRef<GCell> gCell)
{
  data_.get<GPinColumns::cx>()
      = gCell->cx() + data_.get<GPinColumns::offsetCx>();
  data_.get<GPinColumns::cy>()
      = gCell->cy() + data_.get<GPinColumns::offsetCy>();
}

void GPin::updateDensityLocation(SoaRef<GCell> gCell)
{
  data_.get<GPinColumns::cx>()
      = gCell->dCx() + data_.get<GPinColumns::offsetCx>();
  data_.get<GPinColumns::cy>()
      = gCell->dCy() + data_.get<GPinColumns::offsetCy>();
}

void GPin::updateCoordi()
{
  SoaRef<Pin> pb_pin = data_.get<GPinColumns::pins>()[0];
  data_.get<GPinColumns::cx>() = pb_pin->cx();
  data_.get<GPinColumns::cy>() = pb_pin->cy();
  data_.get<GPinColumns::offsetCx>() = pb_pin->getOffsetCx();
  data_.get<GPinColumns::offsetCy>() = pb_pin->getOffsetCy();
}

void GPin::print(utl::Logger* log) const
{
  if (getPbPin()->getDbITerm() != nullptr) {
    log->report("--> print pin: {}", getPbPin()->getDbITerm()->getName());
  } else {
    log->report("pin()->dbIterm() is nullptr!");
  }
  if (data_.get<GPinColumns::gCell>()) {
    if (data_.get<GPinColumns::gCell>()->isInstance()) {
      log->report("GCell*: {}", data_.get<GPinColumns::gCell>()->getName());
    } else {
      log->report("GCell of gpin is filler!");
    }
  } else {
    log->report("gcell of gpin is null");
  }
  log->report(
      "GNet: {}",
      data_.get<GPinColumns::gNet>()->getPbNet()->getDbNet()->getName());
  log->report("pins_.size(): {}", data_.get<GPinColumns::pins>().size());
  log->report("offsetCx_: {}", data_.get<GPinColumns::offsetCx>());
  log->report("offsetCy_: {}", data_.get<GPinColumns::offsetCy>());
  log->report("cx_: {}", data_.get<GPinColumns::cx>());
  log->report("cy_: {}", data_.get<GPinColumns::cy>());
  log->report("maxExpSumX_: {}", data_.get<GPinColumns::maxExpSumX>());
  log->report("maxExpSumY_: {}", data_.get<GPinColumns::maxExpSumY>());
  log->report("minExpSumX_: {}", data_.get<GPinColumns::minExpSumX>());
  log->report("minExpSumY_: {}", data_.get<GPinColumns::minExpSumY>());
  log->report("data_.get<GPinColumns::hasMaxExpSumX>(): {}",
              data_.get<GPinColumns::hasMaxExpSumX>());
  log->report("data_.get<GPinColumns::hasMaxExpSumY>(): {}",
              data_.get<GPinColumns::hasMaxExpSumY>());
  log->report("data_.get<GPinColumns::hasMinExpSumX>(): {}",
              data_.get<GPinColumns::hasMinExpSumX>());
  log->report("data_.get<GPinColumns::hasMinExpSumY>(): {}",
              data_.get<GPinColumns::hasMinExpSumY>());
}

////////////////////////////////////////////////////////
// Bin

Bin::Bin(int x,
         int y,
         int lx,
         int ly,
         int ux,
         int uy,
         float targetDensity,
         std::shared_ptr<NumericStore> storage)
    : data_(std::move(storage))
{
  data_.get<BinColumns::x>() = x;
  data_.get<BinColumns::y>() = y;
  data_.get<BinColumns::lx>() = lx;
  data_.get<BinColumns::ly>() = ly;
  data_.get<BinColumns::ux>() = ux;
  data_.get<BinColumns::uy>() = uy;
  data_.get<BinColumns::targetDensity>() = targetDensity;
}

int64_t Bin::getBinArea() const
{
  return static_cast<int64_t>(dx()) * static_cast<int64_t>(dy());
}

float Bin::getDensity() const
{
  return data_.get<BinColumns::density>();
}

float Bin::getTargetDensity() const
{
  return data_.get<BinColumns::targetDensity>();
}

float Bin::electroFieldX() const
{
  return data_.get<BinColumns::electroFieldX>();
}

float Bin::electroFieldY() const
{
  return data_.get<BinColumns::electroFieldY>();
}

float Bin::electroPhi() const
{
  return data_.get<BinColumns::electroPhi>();
}

void Bin::setDensity(float density)
{
  data_.get<BinColumns::density>() = density;
}

void Bin::setBinTargetDensity(float density)
{
  data_.get<BinColumns::targetDensity>() = density;
}

void Bin::setElectroField(float electroFieldX, float electroFieldY)
{
  data_.get<BinColumns::electroFieldX>() = electroFieldX;
  data_.get<BinColumns::electroFieldY>() = electroFieldY;
}

void Bin::setElectroPhi(float phi)
{
  data_.get<BinColumns::electroPhi>() = phi;
}

////////////////////////////////////////////////
// BinGrid

BinGrid::BinGrid(int lx, int ly, int ux, int uy)
{
  setRegionPoints(lx, ly, ux, uy);
}

void BinGrid::setRegionPoints(int lx, int ly, int ux, int uy)
{
  lx_ = lx;
  ly_ = ly;
  ux_ = ux;
  uy_ = uy;
}

// NOLINTNEXTLINE(performance-unnecessary-value-param)
void BinGrid::setPlacerBase(std::shared_ptr<PlacerBase> pb)
{
  pb_ = std::move(pb);
}

void BinGrid::setLogger(utl::Logger* log)
{
  log_ = log;
}

void BinGrid::setBinTargetDensity(float density)
{
  targetDensity_ = density;
}

void BinGrid::setBinCapScales(std::vector<float> scales)
{
  if (scales.size() == bins_.size()) {
    bin_cap_scale_ = std::move(scales);
  }
}

void BinGrid::setBinCnt(int binCntX, int binCntY)
{
  isSetBinCnt_ = true;
  binCntX_ = binCntX;
  binCntY_ = binCntY;
}

int BinGrid::lx() const
{
  return lx_;
}
int BinGrid::ly() const
{
  return ly_;
}

int BinGrid::ux() const
{
  return ux_;
}

int BinGrid::uy() const
{
  return uy_;
}

int BinGrid::cx() const
{
  return (ux_ + lx_) / 2;
}

int BinGrid::cy() const
{
  return (uy_ + ly_) / 2;
}

int BinGrid::dx() const
{
  return (ux_ - lx_);
}
int BinGrid::dy() const
{
  return (uy_ - ly_);
}
int BinGrid::getBinCntX() const
{
  return binCntX_;
}

int BinGrid::getBinCntY() const
{
  return binCntY_;
}

double BinGrid::getBinSizeX() const
{
  return binSizeX_;
}

double BinGrid::getBinSizeY() const
{
  return binSizeY_;
}

int64_t BinGrid::getOverflowArea() const
{
  return sumOverflowArea_;
}

int64_t BinGrid::getOverflowAreaUnscaled() const
{
  return sumOverflowAreaUnscaled_;
}

static unsigned int roundDownToPowerOfTwo(unsigned int x)
{
  x |= (x >> 1);
  x |= (x >> 2);
  x |= (x >> 4);
  x |= (x >> 8);
  x |= (x >> 16);
  return x ^ (x >> 1);
}

void BinGrid::initBins()
{
  assert(omp_get_thread_num() == 0);
  int64_t totalBinArea
      = static_cast<int64_t>(ux_ - lx_) * static_cast<int64_t>(uy_ - ly_);

  int64_t averagePlaceInstArea = 0;
  if (!pb_->placeInsts().empty()) {
    averagePlaceInstArea = pb_->placeInstsArea() / pb_->placeInsts().size();
  } else {
    log_->warn(GPL, 306, "GPL component has no placed instances.");
  }

  int64_t idealBinArea = 0;
  if (targetDensity_ != 0) {
    idealBinArea
        = std::round(static_cast<float>(averagePlaceInstArea) / targetDensity_);
  }

  int idealBinCnt = 0;
  if (idealBinArea != 0) {
    idealBinCnt = totalBinArea / idealBinArea;
  }
  idealBinCnt = std::max(idealBinCnt, 4);

  dbBlock* block = pb_->db()->getChip()->getBlock();
  log_->info(GPL, 23, "Placement target density:   {:10.4f}", targetDensity_);
  log_->info(GPL,
             24,
             "Movable insts average area: {:10.3f} um^2",
             block->dbuAreaToMicrons(averagePlaceInstArea));
  log_->info(GPL,
             25,
             "Ideal bin area:             {:10.3f} um^2",
             block->dbuAreaToMicrons(idealBinArea));
  log_->info(GPL, 26, "Ideal bin count:            {:10}", idealBinCnt);
  log_->info(GPL,
             27,
             "Total bin area:             {:10.3f} um^2",
             block->dbuAreaToMicrons(totalBinArea));

  if (!isSetBinCnt_) {
    // Consider the apect ratio of the block when computing the number
    // of bins so that the bins remain relatively square.
    const int width = ux_ - lx_;
    const int height = uy_ - ly_;
    const int ratio = roundDownToPowerOfTwo(std::max(width, height)
                                            / std::min(width, height));

    int foundBinCnt = 2;
    // find binCnt: 2, 4, 8, 16, 32, 64, ...
    // s.t. #bins(binCnt) <= idealBinCnt <= #bins(binCnt*2).
    for (foundBinCnt = 2; foundBinCnt <= 1024; foundBinCnt *= 2) {
      if ((foundBinCnt == 2
           || foundBinCnt * (foundBinCnt * ratio) <= idealBinCnt)
          && 4 * foundBinCnt * (foundBinCnt * ratio) > idealBinCnt) {
        break;
      }
    }

    if (width > height) {
      binCntX_ = foundBinCnt * ratio;
      binCntY_ = foundBinCnt;
    } else {
      binCntX_ = foundBinCnt;
      binCntY_ = foundBinCnt * ratio;
    }
  }

  log_->info(
      GPL, 28, "{:21} {:7d} , {:6d}", "Bin count (X, Y):", binCntX_, binCntY_);

  binSizeX_ = static_cast<double>((ux_ - lx_)) / binCntX_;
  binSizeY_ = static_cast<double>((uy_ - ly_)) / binCntY_;

  log_->info(GPL,
             29,
             "{:21} {:7.3f} * {:6.3f} um",
             "Bin size (W * H):",
             block->dbuToMicrons(binSizeX_),
             block->dbuToMicrons(binSizeY_));

  x_edges_.resize(binCntX_ + 1);
  y_edges_.resize(binCntY_ + 1);
  for (int x = 0; x <= binCntX_; ++x) {
    x_edges_[x] = lx_ + std::lround(x * binSizeX_);
  }
  for (int y = 0; y <= binCntY_; ++y) {
    y_edges_[y] = ly_ + std::lround(y * binSizeY_);
  }

  // Allocate numerical rows in FFT order. The Bin views retain their existing
  // y-major API order so diagnostics and scalar reduction order stay unchanged.
  bins_.clear();
  bin_columns_ = std::make_shared<Bin::NumericStore>();
  bins_ = SoaPool<Bin>(bin_columns_);
  bins_.reserve(static_cast<size_t>(binCntX_) * binCntY_);
  for (int x = 0; x < binCntX_; ++x) {
    for (int y = 0; y < binCntY_; ++y) {
      bins_.emplace_back(x,
                         y,
                         lx_ + std::lround(x * binSizeX_),
                         ly_ + std::lround(y * binSizeY_),
                         lx_ + std::lround((x + 1) * binSizeX_),
                         ly_ + std::lround((y + 1) * binSizeY_),
                         targetDensity_,
                         bin_columns_);
    }
  }
  std::vector<uint32_t> y_major;
  y_major.reserve(bins_.size());
  for (int y = 0; y < binCntY_; ++y) {
    for (int x = 0; x < binCntX_; ++x) {
      const auto bin = bins_[static_cast<size_t>(x) * binCntY_ + y];
      y_major.push_back(bin.numericRow().slot());
      if (bin.dx() < 0 || bin.dy() < 0) {
        log_->warn(GPL,
                   34,
                   "Bin (center: {},{}, index: {}) has negative size: {}, {}",
                   bin.cx(),
                   bin.cy(),
                   y * binCntX_ + x,
                   bin.dx(),
                   bin.dy());
      }
    }
  }

  bins_.reorderRows(std::move(y_major));
  log_->info(GPL, 30, "Number of bins:             {:10}", bins_.size());

  // only initialized once
  updateBinsNonPlaceArea();
}

void BinGrid::updateBinsNonPlaceArea()
{
  for (auto bin : bins_) {
    bin.setNonPlaceArea(0);
    bin.setNonPlaceAreaUnscaled(0);
  }

  using Polygon90Set = boost::polygon::polygon_90_set_data<int>;
  using BoostRect = boost::polygon::rectangle_data<int>;
  using boost::polygon::operators::operator+=;
  using boost::polygon::operators::operator&=;

  // For each bin, collect indices of non-place instances whose bbox
  // overlaps it. The per-bin geometric union (which dedupes overlapping
  // fixed macros / blockages) only depends on those instances, so we
  // avoid copying a full design-wide polygon set per bin.
  const auto& non_place_insts = pb_->nonPlaceInsts();
  std::vector<std::vector<int>> bin_insts(bins_.size());
  for (size_t i = 0; i < non_place_insts.size(); ++i) {
    SoaRef<Instance> inst = non_place_insts[i];
    if (inst->lx() >= inst->ux() || inst->ly() >= inst->uy()) {
      continue;
    }
    std::pair<int, int> pairX = getMinMaxIdxX(inst);
    std::pair<int, int> pairY = getMinMaxIdxY(inst);
    for (int y = pairY.first; y < pairY.second; y++) {
      for (int x = pairX.first; x < pairX.second; x++) {
        bin_insts[y * binCntX_ + x].push_back(static_cast<int>(i));
      }
    }
  }

  // Per-bin geometric union area (deduplicated across overlapping
  // fixed instances). Drives nonPlaceAreaUnscaled and the cap below.
  std::vector<int64_t> unionArea(bins_.size(), 0);
  for (size_t i = 0; i < bins_.size(); ++i) {
    const auto& touching = bin_insts[i];
    if (touching.empty()) {
      continue;
    }
    Bin bin = bins_[i];
    if (touching.size() == 1) {
      // Single instance: union == clipped overlap, skip Boost.Polygon.
      SoaRef<Instance> inst = non_place_insts[touching.front()];
      const int rectLx = std::max(bin.lx(), inst->lx());
      const int rectLy = std::max(bin.ly(), inst->ly());
      const int rectUx = std::min(bin.ux(), inst->ux());
      const int rectUy = std::min(bin.uy(), inst->uy());
      if (rectLx < rectUx && rectLy < rectUy) {
        unionArea[i] = static_cast<int64_t>(rectUx - rectLx)
                       * static_cast<int64_t>(rectUy - rectLy);
      }
    } else {
      Polygon90Set local_set;
      for (int idx : touching) {
        SoaRef<Instance> inst = non_place_insts[idx];
        local_set += BoostRect(inst->lx(), inst->ly(), inst->ux(), inst->uy());
      }
      local_set &= BoostRect(bin.lx(), bin.ly(), bin.ux(), bin.uy());
      unionArea[i] = boost::polygon::area(local_set);
    }
    // Note that nonPlaceArea should have scale-down with target
    // density. See MS-replace paper.
    bin.setNonPlaceAreaUnscaled(
        static_cast<int64_t>(unionArea[i] * bin.getTargetDensity()));
  }

  // Per-macro Gaussian smoothing in getOverlapArea spreads density
  // around the macro center; preserve that for non-overlapping cases
  // by accumulating per-instance, then clamp at union-area * 1.10
  // (the same headroom getOverlapArea allows for a single macro) so
  // overlapping macros cannot exceed a single-macro contribution.
  const int dbu_per_micron
      = pb_->db()->getChip()->getBlock()->getDbUnitsPerMicron();
  std::vector<int64_t> nonPlaceAreaRaw(bins_.size(), 0);
  for (auto inst : pb_->nonPlaceInsts()) {
    std::pair<int, int> pairX = getMinMaxIdxX(inst);
    std::pair<int, int> pairY = getMinMaxIdxY(inst);
    for (int y = pairY.first; y < pairY.second; y++) {
      for (int x = pairX.first; x < pairX.second; x++) {
        Bin bin = bins_[y * binCntX_ + x];
        nonPlaceAreaRaw[y * binCntX_ + x]
            += getOverlapArea(bin.ref(), inst, dbu_per_micron);
      }
    }
  }
  for (size_t i = 0; i < bins_.size(); ++i) {
    if (nonPlaceAreaRaw[i] == 0) {
      continue;
    }
    bins_[i].addNonPlaceArea(
        static_cast<int64_t>(nonPlaceAreaRaw[i] * bins_[i].getTargetDensity()));
  }
  for (size_t i = 0; i < bins_.size(); ++i) {
    if (bin_insts[i].empty()) {
      continue;
    }
    Bin bin = bins_[i];
    const int64_t cap
        = static_cast<int64_t>(unionArea[i] * bin.getTargetDensity() * 1.10f);
    if (bin.getNonPlaceArea() > cap) {
      bin.setNonPlaceArea(cap);
    }
  }
}

DensityGridView BinGrid::densityView() const
{
  const auto& c = *bin_columns_;
  return {lx_,
          ly_,
          binCntX_,
          binCntY_,
          binSizeX_,
          binSizeY_,
          x_edges_,
          y_edges_,
          c.column<BinColumns::electroFieldX>(),
          c.column<BinColumns::electroFieldY>()};
}

namespace {
DensityRect densityRect(const GCell& cell)
{
  const auto& row = cell.numericRow();
  return {row.get<GCellColumns::dLx>(),
          row.get<GCellColumns::dLy>(),
          row.get<GCellColumns::dUx>(),
          row.get<GCellColumns::dUy>(),
          row.get<GCellColumns::densityScale>()};
}
}  // namespace

void BinGrid::scatterDensityAreaInPlace(
    const std::vector<GCellRowList>& row_lists,
    int parallel_threads)
{
  const auto grid = densityView();
  auto& instances = bin_columns_->column<BinColumns::instPlacedAreaUnscaled>();
  auto& fillers = bin_columns_->column<BinColumns::fillerArea>();
  const auto& targets = bin_columns_->column<BinColumns::targetDensity>();
  const size_t count = instances.size();
  const auto scatter
      = [&](const GCellRowList& cells, size_t r, int64_t* inst, int64_t* fill) {
          const auto& c = *cells.columns;
          const auto kind = c.at<GCellColumns::kind>(r);
          int64_t* output = kind == CellKind::kFiller ? fill : inst;
          const DensityRect rect{c.at<GCellColumns::dLx>(r),
                                 c.at<GCellColumns::dLy>(r),
                                 c.at<GCellColumns::dUx>(r),
                                 c.at<GCellColumns::dUy>(r),
                                 c.at<GCellColumns::densityScale>(r)};
          grid.forEachOverlap(rect, [&](size_t b, float area) {
            if (kind == CellKind::kMacro) {
              area *= targets[b];
            }
            // Truncate each contribution BEFORE summing, exactly as the native
            // path.
            output[b] += static_cast<int64_t>(area);
          });
        };
  if (parallel_threads == 1) {
    for (const auto& cells : row_lists) {
      for (size_t r : cells.rows) {
        scatter(cells, r, instances.data(), fillers.data());
      }
    }
    return;
  }

  // Use per-worker private grids only when total scratch stays L3-resident
  // (<= 8 MiB); for 512x512+ bin grids or high core counts, fall back to
  // lock-free atomic int64_t accumulation (bit-identical integer addition,
  // zero scratch clear/reduce bandwidth, no thread-count ceiling).
  const size_t bytes_per_worker = 2 * count * sizeof(int64_t);
  const size_t max_private_workers
      = (32 * 1024 * 1024) / std::max<size_t>(1, bytes_per_worker);
  if (static_cast<size_t>(parallel_threads) > max_private_workers
      && count >= 65536) {
#pragma omp parallel num_threads(parallel_threads)
    {
      for (const auto& cells : row_lists) {
#pragma omp for schedule(dynamic, 128)
        for (size_t i = 0; i < cells.rows.size(); ++i) {
          const size_t r = cells.rows[i];
          const auto& c = *cells.columns;
          const auto kind = c.at<GCellColumns::kind>(r);
          int64_t* output
              = kind == CellKind::kFiller ? fillers.data() : instances.data();
          const DensityRect rect{c.at<GCellColumns::dLx>(r),
                                 c.at<GCellColumns::dLy>(r),
                                 c.at<GCellColumns::dUx>(r),
                                 c.at<GCellColumns::dUy>(r),
                                 c.at<GCellColumns::densityScale>(r)};
          grid.forEachOverlap(rect, [&](size_t b, float area) {
            if (kind == CellKind::kMacro) {
              area *= targets[b];
            }
            const int64_t delta = static_cast<int64_t>(area);
#pragma omp atomic update
            output[b] += delta;
          });
        }
      }
    }
    return;
  }

  const int workers = std::min<size_t>(
      parallel_threads, std::max<size_t>(1, max_private_workers));
  scatter_scratch_.resize(static_cast<size_t>(workers) * 2 * count);
#pragma omp parallel num_threads(workers)
  {
    int64_t* inst = scatter_scratch_.data()
                    + static_cast<size_t>(omp_get_thread_num()) * 2 * count;
    int64_t* fill = inst + count;
    std::fill_n(inst, 2 * count, int64_t{0});
    for (const auto& cells : row_lists) {
#pragma omp for schedule(dynamic, 128)
      for (size_t i = 0; i < cells.rows.size(); ++i) {
        scatter(cells, cells.rows[i], inst, fill);
      }
    }
    const int team = omp_get_num_threads();
#pragma omp for
    for (size_t b = 0; b < count; ++b) {
      for (int t = 0; t < team; ++t) {
        const size_t offset = static_cast<size_t>(t) * 2 * count + b;
        instances[b] += scatter_scratch_[offset];
        fillers[b] += scatter_scratch_[offset + count];
      }
    }
  }
}

// Core Part
void BinGrid::updateBinsGCellDensityArea(
    const std::vector<GCellHandle>& cells,
    const std::vector<GCellRowList>& row_lists,
    int parallel_threads)
{
  auto& columns = *bin_columns_;
  auto& inst_area = columns.column<BinColumns::instPlacedAreaUnscaled>();
  auto& filler_area = columns.column<BinColumns::fillerArea>();
  std::fill(inst_area.begin(), inst_area.end(), int64_t{0});
  std::fill(filler_area.begin(), filler_area.end(), int64_t{0});

  // A single scatter implementation for every CPU case, threaded or not, so
  // that every existing test exercises the code that threaded runs use.
#ifdef ENABLE_GPU
  // The device build keeps its pre-existing flat-buffer scatter for threaded
  // runs: that one is thread-order-dependent, and this change cannot
  // re-verify the device path.
  if (parallel_threads > 1) {
    const int nbins = static_cast<int>(bins_.size());
    std::vector<float> inst_area(nbins, 0.0f);
    std::vector<float> filler_area(nbins, 0.0f);
#pragma omp parallel for num_threads(parallel_threads) schedule(dynamic, 128)
    for (const GCellHandle& cell : cells) {
      const std::pair<int, int> pairX = getDensityMinMaxIdxX(cell);
      const std::pair<int, int> pairY = getDensityMinMaxIdxY(cell);
      if (cell->isInstance()) {
        const bool macro = cell->isMacroInstance();
        if (!macro && !cell->isStdInstance()) {
          continue;
        }
        for (int y = pairY.first; y < pairY.second; y++) {
          for (int x = pairX.first; x < pairX.second; x++) {
            const int bi = y * binCntX_ + x;
            Bin bin = bins_[bi];
            float v
                = getOverlapDensityArea(bin, cell) * cell->getDensityScale();
            if (macro) {
              v *= bin.getTargetDensity();
            }
#pragma omp atomic
            inst_area[bi] += v;
          }
        }
      } else if (cell->isFiller()) {
        for (int y = pairY.first; y < pairY.second; y++) {
          for (int x = pairX.first; x < pairX.second; x++) {
            const int bi = y * binCntX_ + x;
            const float v = getOverlapDensityArea(bins_[bi], cell)
                            * cell->getDensityScale();
#pragma omp atomic
            filler_area[bi] += v;
          }
        }
      }
    }
#pragma omp parallel for num_threads(parallel_threads)
    for (int b = 0; b < nbins; b++) {
      bins_[b].setInstPlacedAreaUnscaled(inst_area[b]);
      bins_[b].setFillerArea(filler_area[b]);
    }
  } else {
    scatterDensityAreaInPlace(row_lists, 1);
  }
#else
  scatterDensityAreaInPlace(row_lists, parallel_threads);
#endif

  odb::dbBlock* block = pb_->db()->getChip()->getBlock();
  sumOverflowArea_ = 0;
  sumOverflowAreaUnscaled_ = 0;
  // Compute in contiguous FFT order. Only the final scalar accumulation
  // retains legacy y-major order (including int64 += float conversions).
  overflow_.resize(bins_.size());
  overflow_unscaled_.resize(bins_.size());
  const bool debug_overflow = log_->debugCheck(GPL, "overflow", 1);
#pragma omp parallel for num_threads(parallel_threads)
  for (size_t b = 0; b < bins_.size(); ++b) {
    // Copy unscaled to scaled
    columns.at<BinColumns::instPlacedArea>(b) = inst_area[b];

    int64_t binArea
        = static_cast<int64_t>(columns.at<BinColumns::ux>(b)
                               - columns.at<BinColumns::lx>(b))
          * (columns.at<BinColumns::uy>(b) - columns.at<BinColumns::ly>(b));
    const float binTarget = columns.at<BinColumns::targetDensity>(b);
    const float capScale
        = (b < bin_cap_scale_.size()) ? bin_cap_scale_[b] : 1.0f;
    const float scaledBinArea = static_cast<float>(binArea * binTarget);
    if (compactDensityCapMode_) {
      const float effTarget = std::max(0.15f, binTarget * capScale);
      const float effScaledBinArea = static_cast<float>(binArea * effTarget);
      columns.at<BinColumns::density>(b)
          = ((static_cast<float>(columns.at<BinColumns::instPlacedArea>(b))
              + static_cast<float>(columns.at<BinColumns::fillerArea>(b))
              + static_cast<float>(columns.at<BinColumns::nonPlaceArea>(b)))
             / effScaledBinArea);
    } else {
      const float effScaledBinArea
          = (capScale < 0.9999f)
                ? static_cast<float>(binArea * std::max(0.15f, binTarget * capScale))
                : scaledBinArea;
      columns.at<BinColumns::density>(b)
          = ((static_cast<float>(columns.at<BinColumns::instPlacedArea>(b))
              + static_cast<float>(columns.at<BinColumns::fillerArea>(b))
              + static_cast<float>(columns.at<BinColumns::nonPlaceArea>(b)))
             / effScaledBinArea);
    }

    const float overflowArea = std::max(
        0.0f,
        static_cast<float>(columns.at<BinColumns::instPlacedArea>(b))
            + static_cast<float>(columns.at<BinColumns::nonPlaceArea>(b))
            - scaledBinArea);
    overflow_[b] = overflowArea;

    const float overflowAreaUnscaled = std::max(
        0.0f,
        static_cast<float>(columns.at<BinColumns::instPlacedAreaUnscaled>(b))
            + static_cast<float>(
                columns.at<BinColumns::nonPlaceAreaUnscaled>(b))
            - scaledBinArea);
    overflow_unscaled_[b] = overflowAreaUnscaled;
    if (debug_overflow && overflowAreaUnscaled > 0) {
      debugPrint(log_,
                 GPL,
                 "overflow",
                 1,
                 "overflow:{}, bin:{},{}",
                 block->dbuAreaToMicrons(overflowAreaUnscaled),
                 block->dbuToMicrons(columns.at<BinColumns::lx>(b)),
                 block->dbuToMicrons(columns.at<BinColumns::ly>(b)));
      debugPrint(log_,
                 GPL,
                 "overflow",
                 1,
                 "binArea:{}, scaledBinArea:{}",
                 block->dbuAreaToMicrons(binArea),
                 block->dbuAreaToMicrons(scaledBinArea));
      debugPrint(
          log_,
          GPL,
          "overflow",
          1,
          "bin.instPlacedAreaUnscaled():{}, bin.nonPlaceAreaUnscaled():{}",
          block->dbuAreaToMicrons(
              columns.at<BinColumns::instPlacedAreaUnscaled>(b)),
          block->dbuAreaToMicrons(
              columns.at<BinColumns::nonPlaceAreaUnscaled>(b)));
    }
  }
  for (int y = 0; y < binCntY_; ++y) {
    for (int x = 0; x < binCntX_; ++x) {
      const size_t b = static_cast<size_t>(x) * binCntY_ + y;
      sumOverflowArea_ += overflow_[b];
      sumOverflowAreaUnscaled_ += overflow_unscaled_[b];
    }
  }
}

std::pair<int, int> BinGrid::getDensityMinMaxIdxX(SoaRef<GCell> gcell) const
{
  int lowerIdx = (gcell->dLx() - lx()) / binSizeX_;
  int upperIdx = std::ceil((gcell->dUx() - lx()) / binSizeX_);

  lowerIdx = std::max(lowerIdx, 0);
  upperIdx = std::min(upperIdx, binCntX_);
  return std::make_pair(lowerIdx, upperIdx);
}

std::pair<int, int> BinGrid::getDensityMinMaxIdxY(SoaRef<GCell> gcell) const
{
  int lowerIdx = (gcell->dLy() - ly()) / binSizeY_;
  int upperIdx = std::ceil((gcell->dUy() - ly()) / binSizeY_);

  lowerIdx = std::max(lowerIdx, 0);
  upperIdx = std::min(upperIdx, binCntY_);
  return std::make_pair(lowerIdx, upperIdx);
}

std::pair<int, int> BinGrid::getMinMaxIdxX(SoaRef<Instance> inst) const
{
  int lowerIdx = (inst->lx() - lx()) / binSizeX_;
  int upperIdx = std::ceil((inst->ux() - lx()) / binSizeX_);

  return std::make_pair(std::max(lowerIdx, 0), std::min(upperIdx, binCntX_));
}

std::pair<int, int> BinGrid::getMinMaxIdxY(SoaRef<Instance> inst) const
{
  int lowerIdx = (inst->ly() - ly()) / binSizeY_;
  int upperIdx = std::ceil((inst->uy() - ly()) / binSizeY_);

  return std::make_pair(std::max(lowerIdx, 0), std::min(upperIdx, binCntY_));
}

////////////////////////////////////////////////
// NesterovBaseVars
NesterovBaseVars::NesterovBaseVars(const PlaceOptions& options)
    : isSetBinCnt(options.binGridCntX != 0 && options.binGridCntY != 0),
      useUniformTargetDensity(options.uniformTargetDensityMode),
      placeIosMode(options.placeIosMode),
      targetDensity(options.density),
      compactDensityCap(options.compactDensityCap),
      binCntX(isSetBinCnt ? options.binGridCntX : 0),
      binCntY(isSetBinCnt ? options.binGridCntY : 0),
      minPhiCoef(options.minPhiCoef),
      maxPhiCoef(options.maxPhiCoef),
      initialPlacePerturbationSeed(options.initialPlacePerturbationSeed),
      initialPlacePerturbationDist(options.initialPlacePerturbationDist)
{
}

////////////////////////////////////////////////
// NesterovPlaceVars
NesterovPlaceVars::NesterovPlaceVars(const PlaceOptions& options,
                                     int64_t design_hpwl)
    : maxNesterovIter(options.nesterovPlaceMaxIter),
      initDensityPenalty(options.initDensityPenaltyFactor),
      initWireLengthCoef(options.initWireLengthCoef),
      targetOverflow(options.overflow),
      referenceHpwl(options.referenceHpwl > 0
                        ? options.referenceHpwl
                        : std::max(kReferenceHpwlFloor,
                                   kReferenceHpwlFraction
                                       * static_cast<float>(design_hpwl))),
      routability_end_overflow(options.routabilityCheckOverflow),
      routability_snapshot_overflow(options.routabilitySnapshotOverflow),
      keepResizeBelowOverflow(options.keepResizeBelowOverflow),
      timingDrivenMode(options.timingDrivenMode),
      timingDrivenRepairTiming(options.timingDrivenRepairTiming),
      timingDrivenRepairTnsEndPercent(options.timingDrivenRepairTnsEndPercent),
      routability_driven_mode(options.routabilityDrivenMode),
      disableRevertIfDiverge(options.disableRevertIfDiverge),
      congestionFieldWeight(options.congestionFieldWeight),
      pinAccessRiskWeight(options.routabilityPinAccessRiskWeight)
{
}

////////////////////////////////////////////////
// NesterovBaseCommon
///////////////////////////////////////////////

NesterovBaseCommon::NesterovBaseCommon(
    NesterovBaseVars nbVars,
    // NOLINTNEXTLINE(performance-unnecessary-value-param)
    std::shared_ptr<PlacerBaseCommon> pbc,
    utl::Logger* log,
    int num_threads,
    const Clusters& clusters)
    : nbVars_(nbVars), num_threads_{num_threads}
{
  // hpwl_backend_ and device_state_ are constructed at the end of this ctor
  // body, after gCellStor_ / gPinStor_ / gNetStor_ are populated — the GPU
  // backend needs the device state, and the device state initializer reads
  // those storage vectors.
  assert(omp_get_thread_num() == 0);
  pbc_ = std::move(pbc);
  log_ = log;
  delta_area_ = 0;
  new_gcells_count_ = 0;
  deleted_gcells_count_ = 0;

  // gCellStor init
  gCellStor_.reserve(pbc_->placeInsts().size());

  std::unordered_set<SoaRef<Instance>> in_cluster;
  for (const Cluster& cluster : clusters) {
    SoaRows<Instance> insts;
    for (odb::dbInst* db_inst : cluster) {
      SoaRef<Instance> inst = pbc_->dbToPb(db_inst);
      in_cluster.insert(inst);
      insts.emplace_back(inst);
    }
    gCellStor_.emplace_back(insts, cell_columns_);
  }

  for (SoaRef<Instance> inst : pbc_->placeInsts()) {
    if (in_cluster.find(inst) == in_cluster.end()) {
      gCellStor_.emplace_back(inst, cell_columns_);
    }
  }

  // Instance extension from pin density done in placerBase construction
  if (log_->debugCheck(GPL, "extendPinDensity", 1)) {
    reportInstanceExtensionByPinDensity();
  }

  // TODO:
  // at this moment, GNet and GPin is equal to
  // Net and Pin

  // gPinStor init
  gPinStor_.reserve(pbc_->getPins().size());
  for (auto pin : pbc_->getPins()) {
    GPin myGPin(pin, pin_columns_);
    gPinStor_.push_back(std::move(myGPin));
  }

  // gNetStor init
  gNetStor_.reserve(pbc_->getNets().size());
  for (auto net : pbc_->getNets()) {
    GNet myGNet(net, net_columns_);
    gNetStor_.push_back(std::move(myGNet));
  }

  gCellMap_.assign(
      pbc_->instanceColumns()->column<InstanceColumns::lx>().size(),
      std::numeric_limits<uint32_t>::max());
  // gCell ptr init
  nbc_gcells_.reserve(gCellStor_.size());
  for (auto gCell : gCellStor_) {
    if (!gCell.isInstance()) {
      continue;
    }
    nbc_gcells_.push_back(gCell.ref());
    for (SoaRef<Instance> inst : gCell.insts()) {
      gCellMap_[inst.row()] = gCell.numericRow().slot();
      db_inst_to_nbc_index_map_[inst->dbInst()]
          = gCellStor_.indexOf(gCell.ref());
    }
  }

  // gPin ptr init
  gPinMap_.assign(pbc_->pinColumns()->column<PinColumns::cx>().size(),
                  std::numeric_limits<uint32_t>::max());
  db_iterm_to_index_map_.reserve(gPinStor_.size());
  gPins_.reserve(gPinStor_.size());
  for (size_t i = 0; i < gPinStor_.size(); ++i) {
    GPin gPin = gPinStor_[i];
    gPins_.push_back(gPin.ref());
    gPinMap_[gPin.getPbPin().row()] = gPin.numericRow().slot();
    if (gPin.getPbPin()->isITerm()) {
      db_iterm_to_index_map_[gPin.getPbPin()->getDbITerm()] = i;
    } else if (gPin.getPbPin()->isBTerm()) {
      db_bterm_to_index_map_[gPin.getPbPin()->getDbBTerm()] = i;
    } else {
      debugPrint(log_, GPL, "callbacks", 1, "gPin neither bterm or iterm!");
    }
  }

  // gNet ptr init
  gNets_.reserve(gNetStor_.size());
  gNetMap_.assign(pbc_->netColumns()->column<NetColumns::lx>().size(),
                  std::numeric_limits<uint32_t>::max());
  db_net_to_index_map_.reserve(gNetStor_.size());
  for (size_t i = 0; i < gNetStor_.size(); ++i) {
    GNet gNet = gNetStor_[i];
    gNets_.push_back(gNet.ref());
    gNetMap_[gNet.getPbNet().row()] = gNet.numericRow().slot();
    db_net_to_index_map_[gNet.getPbNet()->getDbNet()] = i;
  }

  // gCellStor_'s pins_ fill
#pragma omp parallel for num_threads(num_threads_)
  for (auto gCell : gCellStor_) {
    if (gCell.isFiller()) {
      continue;
    }

    size_t pin_count = 0;
    for (const auto inst : gCell.insts()) {
      pin_count += inst->getPins().size();
    }
    cell_columns_->at<GCellColumns::gPins>(gCell.numericRow().slot())
        .reserve(pin_count);
    for (SoaRef<Instance> inst : gCell.insts()) {
      for (auto pin : inst->getPins()) {
        gCell.addGPin(pbToNb(pin));
      }
    }
  }

  pin_columns_->column<GPinColumns::gCell>().bindTable(cell_columns_.get());
  pin_columns_->column<GPinColumns::gNet>().bindTable(net_columns_.get());
  // gPinStor_' GNet and GCell fill
#pragma omp parallel for num_threads(num_threads_)
  for (auto gPin : gPinStor_) {
    gPin.setGCell(pbToNb(gPin.getPbPin()->getInstance()));
    gPin.setGNet(pbToNb(gPin.getPbPin()->getNet()));
  }

  // gNetStor_'s GPin fill
#pragma omp parallel for num_threads(num_threads_)
  for (auto gNet : gNetStor_) {
    net_columns_->at<GNetColumns::gPins>(gNet.numericRow().slot())
        .reserve(gNet.getPbNet()->getPins().size());
    for (auto pin : gNet.getPbNet()->getPins()) {
      gNet.addGPin(pbToNb(pin));
    }
  }

  rebuildSoaTopology();

  // Construct the device-side coordinate pool (instance coords, per-pin
  // offsets, net→pin CSR) only when the GPU path is selected at run time.
  // The HPWL backend factory then takes a pointer to it; the GPU backend
  // borrows the pool, the CPU backend ignores it.
#ifdef ENABLE_GPU
  if (gpuEnabled()) {
    device_state_
        = std::make_unique<DeviceState>(gCellStor_, gPinStor_, gNetStor_);
  }
#endif
  BackendContext nbc_ctx;
  nbc_ctx.nbc = this;
  nbc_ctx.device_state = device_state_.get();
  nbc_ctx.num_threads = num_threads_;
  nbc_ctx.place_ios_mode = nbVars_.placeIosMode;
  hpwl_backend_ = makeHpwlBackend(nbc_ctx);
  debugPrint(log_, GPL, "init", 1, "HPWL backend: {}", hpwl_backend_->name());

  // WA wirelength gradient dispatcher. Same factory pattern as
  // hpwl_backend_; routes through device_state_ on the GPU path.
  wl_grad_backend_ = makeWirelengthGradientBackend(nbc_ctx);
  debugPrint(log_,
             GPL,
             "init",
             1,
             "WA wirelength gradient backend: {}",
             wl_grad_backend_->name());
}

SoaRef<GCell> NesterovBaseCommon::pbToNb(SoaRef<Instance> inst) const
{
  if (!inst || inst.storage() != pbc_->instanceColumns().get()
      || inst.row() >= gCellMap_.size()
      || gCellMap_[inst.row()] == std::numeric_limits<uint32_t>::max()) {
    return {};
  }
  return {cell_columns_.get(), gCellMap_[inst.row()]};
}

SoaRef<GPin> NesterovBaseCommon::pbToNb(SoaRef<Pin> pin) const
{
  if (!pin || pin.storage() != pbc_->pinColumns().get()
      || pin.row() >= gPinMap_.size()
      || gPinMap_[pin.row()] == std::numeric_limits<uint32_t>::max()) {
    return {};
  }
  return {pin_columns_.get(), gPinMap_[pin.row()]};
}

SoaRef<GNet> NesterovBaseCommon::pbToNb(SoaRef<Net> net) const
{
  if (!net || net.storage() != pbc_->netColumns().get()
      || net.row() >= gNetMap_.size()
      || gNetMap_[net.row()] == std::numeric_limits<uint32_t>::max()) {
    return {};
  }
  return {net_columns_.get(), gNetMap_[net.row()]};
}

SoaRef<GCell> NesterovBaseCommon::dbToNb(odb::dbInst* inst) const
{
  SoaRef<Instance> pbInst = pbc_->dbToPb(inst);
  return pbToNb(pbInst);
}

SoaRef<GPin> NesterovBaseCommon::dbToNb(odb::dbITerm* pin) const
{
  SoaRef<Pin> pbPin = pbc_->dbToPb(pin);
  return pbToNb(pbPin);
}

SoaRef<GPin> NesterovBaseCommon::dbToNb(odb::dbBTerm* pin) const
{
  SoaRef<Pin> pbPin = pbc_->dbToPb(pin);
  return pbToNb(pbPin);
}

SoaRef<GNet> NesterovBaseCommon::dbToNb(odb::dbNet* net) const
{
  SoaRef<Net> pbNet = pbc_->dbToPb(net);
  return pbToNb(pbNet);
}

//
// WA force cals - wlCoeffX / wlCoeffY
//
// * Note that wlCoeffX and wlCoeffY is 1/gamma
// in ePlace paper.
//
// _native is the CPU OMP loop body; the public updateWireLengthForceWA
// dispatcher lives in wirelengthGradient.cpp and routes through
// wl_grad_backend_ (CPU or GPU). CpuWirelengthGradientBackend calls into
// this method.
void NesterovBaseCommon::updateWireLengthForceWA_native(float wlCoeffX,
                                                        float wlCoeffY)
{
  assert(omp_get_thread_num() == 0);
  if (!log_->debugCheck(GPL, "wlUpdateWA", 1)) {
    updateWireLengthForceWA_soa(wlCoeffX, wlCoeffY);
    return;
  }
  pin_gradients_valid_ = false;
  // clear all WA variables.
#pragma omp parallel for num_threads(num_threads_)
  for (auto gPin : gPinStor_) {
    gPin.clearWaVars();
  }

  // If checks are very expensive, so short circuit them if debug is not enabled
  bool debug_enabled = log_->debugCheck(GPL, "wlUpdateWA", 1);
#pragma omp parallel for num_threads(num_threads_)
  for (auto gNet : gNetStor_) {
    gNet.clearWaVars();
    gNet.updateBox();

    for (auto gPin : gNet.getGPins()) {
      // The WA terms are shift invariant:
      //
      //   Sum(x_i * exp(x_i))    Sum(x_i * exp(x_i - C))
      //   -----------------    = -----------------
      //   Sum(exp(x_i))          Sum(exp(x_i - C))
      //
      // So we shift to keep the exponential from overflowing
      float expMinX = (gNet.lx() - gPin->cx()) * wlCoeffX;
      float expMaxX = (gPin->cx() - gNet.ux()) * wlCoeffX;
      float expMinY = (gNet.ly() - gPin->cy()) * wlCoeffY;
      float expMaxY = (gPin->cy() - gNet.uy()) * wlCoeffY;

      // min x
      if (expMinX > nbVars_.minWireLengthForceBar) {
        gPin->setMinExpSumX(fastExp(expMinX));
        gNet.addWaExpMinSumX(gPin->minExpSumX());
        gNet.addWaXExpMinSumX(gPin->cx() * gPin->minExpSumX());
        if (debug_enabled && gPin->getGCell()
            && gPin->getGCell()->isInstance()) {
          debugPrint(log_,
                     GPL,
                     "wlUpdateWA",
                     1,
                     "MinX updated: {} {:g}",
                     gPin->getGCell()->getName(),
                     gPin->minExpSumX());
        }
      }

      // max x
      if (expMaxX > nbVars_.minWireLengthForceBar) {
        gPin->setMaxExpSumX(fastExp(expMaxX));
        gNet.addWaExpMaxSumX(gPin->maxExpSumX());
        gNet.addWaXExpMaxSumX(gPin->cx() * gPin->maxExpSumX());
        if (debug_enabled && gPin->getGCell()
            && gPin->getGCell()->isInstance()) {
          debugPrint(log_,
                     GPL,
                     "wlUpdateWA",
                     1,
                     "MaxX updated: {} {:g}",
                     gPin->getGCell()->getName(),
                     gPin->maxExpSumX());
        }
      }

      // min y
      if (expMinY > nbVars_.minWireLengthForceBar) {
        gPin->setMinExpSumY(fastExp(expMinY));
        gNet.addWaExpMinSumY(gPin->minExpSumY());
        gNet.addWaYExpMinSumY(gPin->cy() * gPin->minExpSumY());
        if (debug_enabled && gPin->getGCell()
            && gPin->getGCell()->isInstance()) {
          debugPrint(log_,
                     GPL,
                     "wlUpdateWA",
                     1,
                     "MinY updated: {} {:g}",
                     gPin->getGCell()->getName(),
                     gPin->minExpSumY());
        }
      }

      // max y
      if (expMaxY > nbVars_.minWireLengthForceBar) {
        gPin->setMaxExpSumY(fastExp(expMaxY));
        gNet.addWaExpMaxSumY(gPin->maxExpSumY());
        gNet.addWaYExpMaxSumY(gPin->cy() * gPin->maxExpSumY());
        if (debug_enabled && gPin->getGCell()
            && gPin->getGCell()->isInstance()) {
          debugPrint(log_,
                     GPL,
                     "wlUpdateWA",
                     1,
                     "MaxY updated: {} {:g}",
                     gPin->getGCell()->getName(),
                     gPin->maxExpSumY());
        }
      }
    }
  }
}

SoaRef<GCell> NesterovBaseCommon::getGCell(size_t index)
{
  if (index >= gCellStor_.size()) {
    log_->error(utl::GPL,
                316,
                "getGCell: index {} out of bounds (gCellStor_.size() = {}).",
                index,
                gCellStor_.size());
  }
  return gCellStor_.ref(index);
}

size_t NesterovBaseCommon::getGCellIndex(SoaRef<GCell> gCell) const
{
  return gCellStor_.indexOf(gCell);
}

// get x,y WA Gradient values with given GCell
FloatPoint NesterovBaseCommon::getWireLengthGradientWA(SoaRef<GCell> gCell,
                                                       float wlCoeffX,
                                                       float wlCoeffY) const
{
  if (!log_->debugCheck(GPL, "getGradientWA", 1)
      && !log_->debugCheck(GPL, "getGradientWAPin", 1)) {
    return getWireLengthGradientWA_soa(gCell, wlCoeffX, wlCoeffY);
  }
  FloatPoint gradientPair;

  for (auto gPin : gCell->gPins()) {
    auto tmpPair = getWireLengthGradientPinWA(gPin, wlCoeffX, wlCoeffY);

    debugPrint(log_,
               GPL,
               "getGradientWA",
               1,
               "wlPair: {:g} {:g}",
               tmpPair.x,
               tmpPair.y);

    // apply timing/custom net weight
    tmpPair.x *= gPin->getGNet()->getTotalWeight();
    tmpPair.y *= gPin->getGNet()->getTotalWeight();

    gradientPair.x += tmpPair.x;
    gradientPair.y += tmpPair.y;
  }

  if (gCell->isInstance()) {
    debugPrint(log_,
               GPL,
               "getGradientWA",
               1,
               "{}, gradient: {:g} {:g}",
               gCell->getName(),
               gradientPair.x,
               gradientPair.y);
  }

  // return sum
  return gradientPair;
}

// get x,y WA Gradient values from GPin
// Please check the JingWei's Ph.D. thesis full paper,
// Equation (4.13)
//
// You can't understand the following function
// unless you read the (4.13) formula
FloatPoint NesterovBaseCommon::getWireLengthGradientPinWA(SoaRef<GPin> gPin,
                                                          float wlCoeffX,
                                                          float wlCoeffY) const
{
  float gradientMinX = 0, gradientMinY = 0;
  float gradientMaxX = 0, gradientMaxY = 0;

  // min x
  if (gPin->hasMinExpSumX()) {
    // from Net.
    float waExpMinSumX = gPin->getGNet()->waExpMinSumX();
    float waXExpMinSumX = gPin->getGNet()->waXExpMinSumX();

    gradientMinX
        = (waExpMinSumX * (gPin->minExpSumX() * (1.0 - wlCoeffX * gPin->cx()))
           + wlCoeffX * gPin->minExpSumX() * waXExpMinSumX)
          / (waExpMinSumX * waExpMinSumX);
  }

  // max x
  if (gPin->hasMaxExpSumX()) {
    float waExpMaxSumX = gPin->getGNet()->waExpMaxSumX();
    float waXExpMaxSumX = gPin->getGNet()->waXExpMaxSumX();

    gradientMaxX
        = (waExpMaxSumX * (gPin->maxExpSumX() * (1.0 + wlCoeffX * gPin->cx()))
           - wlCoeffX * gPin->maxExpSumX() * waXExpMaxSumX)
          / (waExpMaxSumX * waExpMaxSumX);
  }

  // min y
  if (gPin->hasMinExpSumY()) {
    float waExpMinSumY = gPin->getGNet()->waExpMinSumY();
    float waYExpMinSumY = gPin->getGNet()->waYExpMinSumY();

    gradientMinY
        = (waExpMinSumY * (gPin->minExpSumY() * (1.0 - wlCoeffY * gPin->cy()))
           + wlCoeffY * gPin->minExpSumY() * waYExpMinSumY)
          / (waExpMinSumY * waExpMinSumY);
  }

  // max y
  if (gPin->hasMaxExpSumY()) {
    float waExpMaxSumY = gPin->getGNet()->waExpMaxSumY();
    float waYExpMaxSumY = gPin->getGNet()->waYExpMaxSumY();

    gradientMaxY
        = (waExpMaxSumY * (gPin->maxExpSumY() * (1.0 + wlCoeffY * gPin->cy()))
           - wlCoeffY * gPin->maxExpSumY() * waYExpMaxSumY)
          / (waExpMaxSumY * waExpMaxSumY);
  }

  debugPrint(log_,
             GPL,
             "getGradientWAPin",
             1,
             "{}, X[{:g} {:g}]  Y[{:g} {:g}]",
             gPin->getGCell()->getName(),
             gradientMinX,
             gradientMaxX,
             gradientMinY,
             gradientMaxY);

  return FloatPoint(gradientMinX - gradientMaxX, gradientMinY - gradientMaxY);
}

FloatPoint NesterovBaseCommon::getWireLengthPreconditioner(
    SoaRef<GCell> gCell) const
{
  return FloatPoint(gCell->gPins().size(), gCell->gPins().size());
}

void NesterovBaseCommon::refreshCellLocks()
{
  // Incremental phase 2 unlocks physical instances while retaining GCells.
  // Refresh the numerical flag at that boundary, outside the iteration loop.
  for (auto cell : gCellStor_) {
    cell.numericRow().get<GCellColumns::locked>() = std::any_of(
        cell.insts().begin(), cell.insts().end(), [](SoaRef<Instance> inst) {
          return inst->isLocked();
        });
  }
}

void NesterovBaseCommon::updateDbGCells()
{
  if (db_cbk_) {
    db_cbk_->removeOwner();
  }

  for (auto gCell : getGCells()) {
    if (gCell->isInstance()) {
      for (SoaRef<Instance> inst : gCell->insts()) {
        odb::dbInst* db_inst = inst->dbInst();
        db_inst->setPlacementStatus(odb::dbPlacementStatus::PLACED);

        // pad awareness on X coordinates
        db_inst->setLocation(gCell->dCx() - inst->dx() / 2
                                 + pbc_->siteSizeX() * pbc_->getPadLeft(),
                             gCell->dCy() - inst->dy() / 2);
      }
    }
  }

  if (db_cbk_) {
    db_cbk_->addOwner(pbc_->db()->getChip()->getBlock());
  }
}

// NesterovBaseCommon::getHpwl() is defined out-of-line in src/hpwl.cpp, where
// it delegates to the HpwlBackend (CPU or GPU) chosen at construction.

void NesterovBaseCommon::resetMinRcCellSize()
{
  min_rc_width_.clear();
  min_rc_height_.clear();
  min_rc_width_.shrink_to_fit();
  min_rc_height_.shrink_to_fit();
}

void NesterovBaseCommon::resizeMinRcCellSize()
{
  min_rc_width_.resize(nbc_gcells_.size(), 0);
  min_rc_height_.resize(nbc_gcells_.size(), 0);
}

void NesterovBaseCommon::updateMinRcCellSize()
{
  for (size_t idx = 0; idx < nbc_gcells_.size(); ++idx) {
    const auto gCell = nbc_gcells_[idx];
    if (!gCell->isStdInstance()) {
      continue;
    }

    min_rc_width_[idx] = gCell->dx();
    min_rc_height_[idx] = gCell->dy();
  }
}

void NesterovBaseCommon::revertGCellSizeToMinRc()
{
  for (size_t idx = 0; idx < nbc_gcells_.size(); ++idx) {
    const auto gCell = nbc_gcells_[idx];
    if (!gCell->isStdInstance()) {
      continue;
    }

    const int dx = min_rc_width_[idx];
    const int dy = min_rc_height_[idx];

    if (static_cast<int64_t>(dx) * dy > gCell->insts()[0]->getArea()) {
      gCell->setSize(dx, dy, GCell::GCellChange::kRoutability);
    } else {
      gCell->setSize(dx, dy, GCell::GCellChange::kNone);
    }
  }
}

SoaRef<GCell> NesterovBaseCommon::getGCellByIndex(size_t idx)
{
  if (idx >= gCellStor_.size()) {
    log_->error(GPL,
                315,
                "getGCellByIndex out of bounds: idx = {}, size = {}",
                idx,
                gCellStor_.size());
  }
  return gCellStor_.ref(idx);
}

// Rebuild ordered adjacency and optimizer-index maps after DB repair.
// Row references survive growth and swap/remove; this boundary incorporates
// changed DB connectivity rather than repairing addresses into object arrays.
void NesterovBaseCommon::fixPointers()
{
  pin_gradients_valid_ = false;
  nbc_gcells_.clear();
  gCellMap_.assign(
      pbc_->instanceColumns()->column<InstanceColumns::lx>().size(),
      std::numeric_limits<uint32_t>::max());
  db_inst_to_nbc_index_map_.clear();
  nbc_gcells_.reserve(gCellStor_.size());
  for (auto gCell : gCellStor_) {
    if (!gCell.isInstance()) {
      continue;
    }
    nbc_gcells_.push_back(gCell.ref());
    for (SoaRef<Instance> inst : gCell.insts()) {
      gCellMap_[inst.row()] = gCell.numericRow().slot();
      db_inst_to_nbc_index_map_[inst->dbInst()]
          = gCellStor_.indexOf(gCell.ref());
    }
  }

  gPins_.clear();
  gPinMap_.assign(pbc_->pinColumns()->column<PinColumns::cx>().size(),
                  std::numeric_limits<uint32_t>::max());
  db_iterm_to_index_map_.clear();
  db_bterm_to_index_map_.clear();
  gPins_.reserve(gPinStor_.size());
  for (size_t i = 0; i < gPinStor_.size(); ++i) {
    GPin gPin = gPinStor_[i];
    gPins_.push_back(gPin.ref());
    gPinMap_[gPin.getPbPin().row()] = gPin.numericRow().slot();
    if (gPin.getPbPin()->isITerm()) {
      db_iterm_to_index_map_[gPin.getPbPin()->getDbITerm()] = i;
    } else if (gPin.getPbPin()->isBTerm()) {
      db_bterm_to_index_map_[gPin.getPbPin()->getDbBTerm()] = i;
    } else {
      debugPrint(log_, GPL, "callbacks", 1, "gPin neither bterm or iterm!");
    }
  }

  gNets_.clear();
  gNetMap_.assign(pbc_->netColumns()->column<NetColumns::lx>().size(),
                  std::numeric_limits<uint32_t>::max());
  db_net_to_index_map_.clear();
  gNets_.reserve(gNetStor_.size());
  for (size_t i = 0; i < gNetStor_.size(); ++i) {
    GNet gNet = gNetStor_[i];
    gNets_.push_back(gNet.ref());
    gNetMap_[gNet.getPbNet().row()] = gNet.numericRow().slot();
    db_net_to_index_map_[gNet.getPbNet()->getDbNet()] = i;
  }

  for (auto gCell : gCellStor_) {
    if (gCell.isFiller()) {
      continue;
    }

    gCell.clearGPins();
    for (SoaRef<Instance> inst : gCell.insts()) {
      for (odb::dbITerm* iterm : inst->dbInst()->getITerms()) {
        if (isValidSigType(iterm->getSigType())) {
          auto it = db_iterm_to_index_map_.find(iterm);
          if (it != db_iterm_to_index_map_.end()) {
            // Like the initial netlist, a gcell only has pins on nets with
            // a GNet. The resizer only buffers nets that gpl places, so a
            // new pin on any other net breaks that agreement.
            odb::dbNet* db_net = iterm->getNet();
            if (db_net == nullptr) {
              continue;
            }
            if (!db_net_to_index_map_.contains(db_net)) {
              log_->error(GPL,
                          335,
                          "Pin {} is on net {} ({}), which global placement "
                          "does not place.",
                          iterm->getName(),
                          db_net->getName(),
                          db_net->getSigType().getString());
            }
            size_t gpin_index = it->second;
            gCell.addGPin(gPinStor_[gpin_index].ref());
          } else {
            debugPrint(log_,
                       GPL,
                       "callbacks",
                       1,
                       "warning: gpin nullptr (from iterm:{}) in gcell:{}",
                       iterm->getName(),
                       inst->dbInst()->getName());
          }
        }
      }
    }
  }

  for (auto gPin : gPinStor_) {
    auto iterm = gPin.getPbPin()->getDbITerm();
    if (iterm != nullptr) {
      if (isValidSigType(iterm->getSigType())) {
        auto inst_it = db_inst_to_nbc_index_map_.find(iterm->getInst());
        auto net_it = db_net_to_index_map_.find(iterm->getNet());

        if (inst_it != db_inst_to_nbc_index_map_.end()) {
          gPin.setGCell(gCellStor_[inst_it->second].ref());
        }

        if (net_it != db_net_to_index_map_.end()) {
          gPin.setGNet(gNetStor_[net_it->second].ref());
        } else {
          debugPrint(
              log_,
              GPL,
              "callbacks",
              1,
              "warning: Net not found in db_net_map_ for ITerm: {} -> {}",
              iterm->getNet()->getName(),
              iterm->getName());
        }
      } else {
        debugPrint(log_,
                   GPL,
                   "callbacks",
                   1,
                   "warning: invalid type itermType: {}",
                   iterm->getSigType().getString());
      }
    }
  }

  for (auto gNet : gNetStor_) {
    gNet.clearGPins();
    for (odb::dbITerm* iterm : gNet.getPbNet()->getDbNet()->getITerms()) {
      if (isValidSigType(iterm->getSigType())) {
        auto it = db_iterm_to_index_map_.find(iterm);
        if (it != db_iterm_to_index_map_.end()) {
          size_t gpin_index = it->second;
          gNet.addGPin(gPinStor_[gpin_index].ref());
        }
      }
    }

    for (odb::dbBTerm* bterm : gNet.getPbNet()->getDbNet()->getBTerms()) {
      if (isValidSigType(bterm->getSigType())) {
        auto it = db_bterm_to_index_map_.find(bterm);
        if (it != db_bterm_to_index_map_.end()) {
          size_t gpin_index = it->second;
          gNet.addGPin(gPinStor_[gpin_index].ref());
          // Refresh the BTerm relation from live DB connectivity, as for
          // ITerms above. Swap/remove permutes pool IDs, not stable rows.
          gPinStor_[gpin_index].setGNet(gNet.ref());
        } else {
          debugPrint(log_,
                     GPL,
                     "callbacks",
                     1,
                     "warning: gpin not found for BTerm: {}",
                     bterm->getName());
        }
      }
    }
  }

  rebuildSoaTopology();

#ifdef ENABLE_GPU
  // gCellStor_ contents were rebuilt — any device coord copy is stale.
  if (device_state_) {
    device_state_->invalidateCoords();
  }
#endif
}

void NesterovBaseCommon::rebuildDeviceState()
{
#ifdef ENABLE_GPU
  // The TD repair callbacks created, destroyed (swap-remove permutes
  // storage indices), and resized instances; every construction-time view
  // and CSR in the DeviceState is invalid. Rebuild in place — backends
  // borrow the DeviceState by pointer and re-fetch views per call, so the
  // object identity must survive. fixPointers() must have run first so the
  // host-side gPin→gCell/gNet wiring this reads is consistent.
  if (device_state_) {
    device_state_->rebuild(gCellStor_, gPinStor_, gNetStor_);
  }
#endif
}

void NesterovBaseCommon::refreshDeviceNetWeights()
{
#ifdef ENABLE_GPU
  if (device_state_) {
    device_state_->refreshNetWeights(gNetStor_);
  }
#endif
}

void NesterovBaseCommon::reportInstanceExtensionByPinDensity() const
{
  int64_t total_original_area = 0;
  int64_t total_extended_area = 0;
  int64_t total_area_diff = 0;
  int increased_instance_count = 0;
  int64_t increased_area = 0;
  int decreased_instance_count = 0;
  int64_t decreased_area = 0;
  int unchanged_instance_count = 0;
  int total_instance_count = 0;
  struct MasterStats
  {
    int instance_count = 0;
    int pin_count = 0;
    double total_original_area = 0;
    double total_extended_area = 0;
    float original_area_per_pin = 0.0;
    float extended_area_per_pin = 0.0;
    float area_diff = 0.0;
  };
  static std::unordered_map<std::string, struct MasterStats> master_stats_map;

  odb::dbBlock* block = pbc_->db()->getChip()->getBlock();

  for (auto gcell : gCellStor_) {
    if (!gcell.isInstance()) {
      continue;
    }
    odb::dbInst* db_inst = gcell.insts()[0]->dbInst();
    odb::dbBox* bbox = db_inst->getBBox();
    if (!bbox) {
      continue;
    }
    ++total_instance_count;
    int orig_dx = bbox->getDX();
    int orig_dy = bbox->getDY();
    int64_t orig_area
        = static_cast<int64_t>(orig_dx) * static_cast<int64_t>(orig_dy);

    int ext_dx = gcell.ux() - gcell.lx();
    int ext_dy = gcell.uy() - gcell.ly();
    int64_t ext_area
        = static_cast<int64_t>(ext_dx) * static_cast<int64_t>(ext_dy);

    total_original_area += orig_area;
    total_extended_area += ext_area;
    int64_t area_diff = ext_area - orig_area;
    total_area_diff += area_diff;

    if (area_diff > 0) {
      ++increased_instance_count;
      increased_area += area_diff;
    } else if (area_diff < 0) {
      ++decreased_instance_count;
      decreased_area += -area_diff;
    } else {
      ++unchanged_instance_count;
    }

    // Collect per-master statistics
    odb::dbMaster* master = db_inst->getMaster();
    std::string master_name = master->getName();
    auto& stats = master_stats_map[master_name];
    stats.instance_count += 1;
    if (stats.pin_count == 0) {
      stats.pin_count = db_inst->getITerms().size();
    }
    stats.total_original_area = block->dbuAreaToMicrons(orig_area);
    stats.total_extended_area = block->dbuAreaToMicrons(ext_area);

    // Save area per pin
    int pin_count = db_inst->getITerms().size();
    if (pin_count > 0) {
      stats.original_area_per_pin
          = block->dbuAreaToMicrons(orig_area) / pin_count;
      stats.extended_area_per_pin
          = block->dbuAreaToMicrons(ext_area) / pin_count;
    }
    // Populate area_diff as the percentage difference between extended and
    // original area
    if (orig_area != 0) {
      stats.area_diff = 100.0f
                        * (static_cast<float>(ext_area - orig_area)
                           / static_cast<float>(orig_area));
    } else {
      stats.area_diff = 0.0f;
    }
  }

  // Log per-master statistics
  log_->report("NB Per-master statistics:");
  for (const auto& entry : master_stats_map) {
    const std::string& master_name = entry.first;
    const MasterStats& stats = entry.second;
    log_->report(
        "  Master: {} | Instances: {} | Pins: {} | Total original area: {} "
        "um^2 | Total extended area: {} um^2 | Area diff: {:.2f}% | Original "
        "area/pin: {:.4f} um^2 | Extended area/pin: {:.4f} um^2",
        master_name,
        stats.instance_count,
        stats.pin_count,
        stats.total_original_area,
        stats.total_extended_area,
        stats.area_diff,
        stats.original_area_per_pin,
        stats.extended_area_per_pin);
  }

  // Write per-master statistics to CSV
  const std::string csv_filename = "inflation_stats.csv";
  std::ofstream csv_file(csv_filename, std::ios::out);
  if (csv_file.is_open()) {
    csv_file << "master_name,instance_count,pin_count,total_original_area_um2,"
                "total_extended_area_um2,area_diff_percent,original_area_per_"
                "pin_um2,extended_area_per_pin_um2\n";
    for (const auto& entry : master_stats_map) {
      const std::string& master_name = entry.first;
      const MasterStats& stats = entry.second;
      csv_file << master_name << "," << stats.instance_count << ","
               << stats.pin_count << "," << stats.total_original_area << ","
               << stats.total_extended_area << "," << stats.area_diff << ","
               << stats.original_area_per_pin << ","
               << stats.extended_area_per_pin << "\n";
    }
    csv_file.close();
  }

  log_->report("NB Total original area: {} um^2",
               block->dbuAreaToMicrons(total_original_area));
  log_->report("NB Total extended area: {} um^2",
               block->dbuAreaToMicrons(total_extended_area));
  log_->report("NB Total area difference (extended - original): {} um^2",
               block->dbuAreaToMicrons(total_area_diff));
  log_->report("NB Total area increased: {} um^2 ({} instances)",
               block->dbuAreaToMicrons(increased_area),
               increased_instance_count);
  log_->report("NB Total area decreased: {} um^2 ({} instances)",
               block->dbuAreaToMicrons(decreased_area),
               decreased_instance_count);
  log_->report(
      "NB Total area modified (sum of increases and decreases): {} um^2",
      block->dbuAreaToMicrons(increased_area + decreased_area));
  if (total_original_area != 0) {
    double rel_diff = static_cast<double>(total_area_diff)
                      / static_cast<double>(total_original_area);
    log_->report("NB Relative area difference: {:.2f}%%", rel_diff * 100.0);
  }
  log_->report("NB Number of instances with increased area: {}",
               increased_instance_count);
  log_->report("NB Number of instances with decreased area: {}",
               decreased_instance_count);
  log_->report("NB Number of instances with unchanged area: {}",
               unchanged_instance_count);
  if (total_instance_count != 0) {
    double percent_increased = static_cast<double>(increased_instance_count)
                               / static_cast<double>(total_instance_count)
                               * 100.0;
    double percent_decreased = static_cast<double>(decreased_instance_count)
                               / static_cast<double>(total_instance_count)
                               * 100.0;
    double percent_unchanged = static_cast<double>(unchanged_instance_count)
                               / static_cast<double>(total_instance_count)
                               * 100.0;
    log_->report("NB Percentage of instances with increased area: {:.2f}%%",
                 percent_increased);
    log_->report("NB Percentage of instances with decreased area: {:.2f}%%",
                 percent_decreased);
    log_->report("NB Percentage of instances with unchanged area: {:.2f}%%",
                 percent_unchanged);
  }
}

// Calculate a random initial placement perturbation offset.
// Standard cells are shifted by random offsets drawn from a 2D circular
// Gaussian distribution.
//
// The displacement is generated by sampling independent normal distributions
// in X and Y with standard deviation sigma:
//   sigma = r_dbu * sqrt(-1 / (2 * ln(1 - P)))
//
// where r_dbu is the target perturbation radius in DBUs, and P is the target
// probability (99.5%) of a cell falling within the circle of radius r_dbu.
// This Rayleigh-distributed radius has:
//   sigma \approx 0.3071963263271184 * r_dbu.
//
// The target perturbation radius defaults to min(site_y, 0.5 micron) if not
// explicitly set by -perturb_dist.
std::pair<int, int> NesterovBase::calculatePlacementPerturbationOffset(
    int dbu_per_micron) const
{
  int site_y = pb_->getSiteSizeY();
  if (site_y <= 0) {
    return {0, 0};
  }

  // If perturbation distance is explicitly set to 0, skip perturbation.
  if (nbVars_.initialPlacePerturbationDist == 0.0f) {
    return {0, 0};
  }

  double r_dbu = 0.0;
  if (nbVars_.initialPlacePerturbationDist > 0.0f) {
    r_dbu = nbVars_.initialPlacePerturbationDist * (dbu_per_micron / 1000.0);
  } else {
    r_dbu = std::min(0.5 * dbu_per_micron, static_cast<double>(site_y));
  }

  // To ensure that 99.5% of the perturbations fall within a circle of radius
  // r_dbu, we use a Rayleigh distribution for the radial distance R = sqrt(X^2
  // + Y^2). CDF(r) = 1 - exp(-r^2 / (2 * sigma^2)) = 0.995 => sigma = r_dbu *
  // sqrt(-1 / (2 * ln(0.005))) sigma \approx 0.3071963263271184 * r_dbu.
  const double sigma = r_dbu * 0.3071963263271184;

  boost::random::normal_distribution<double> dist(0.0, sigma);

  double dx = dist(generator_);
  double dy = dist(generator_);

  int x_offset = std::round(dx);
  int y_offset = std::round(dy);

  return {x_offset, y_offset};
}

////////////////////////////////////////////////
// NesterovBase

NesterovBase::NesterovBase(
    NesterovBaseVars nbVars,
    // NOLINTNEXTLINE(performance-unnecessary-value-param)
    std::shared_ptr<PlacerBase> pb,
    // NOLINTNEXTLINE(performance-unnecessary-value-param)
    std::shared_ptr<NesterovBaseCommon> nbc,
    utl::Logger* log)
    : nbVars_(nbVars), generator_(nbVars.initialPlacePerturbationSeed)
{
  pb_ = std::move(pb);
  nbc_ = std::move(nbc);
  log_ = log;
  // Touch the GPU-path bookkeeping fields: only ENABLE_GPU code reads them,
  // and this no-op use keeps CPU-only clang builds (-Wunused-private-field)
  // quiet without [[maybe_unused]], which gcc ignores on non-static data
  // members and escalates under -Werror=attributes.
  (void) host_coords_fresh_;
  (void) use_device_density_;
  log_->info(GPL,
             33,
             "---- Initialize Nesterov Region: {}",
             pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level");

  // area update from pb
  stdInstsArea_ = pb_->stdInstsArea();
  macroInstsArea_ = pb_->macroInstsArea();

  int dbu_per_micron = pb_->db()->getChip()->getBlock()->getDbUnitsPerMicron();

  // update gFillerCells
  initFillerGCells();

  nb_gcells_.reserve(pb_->getInsts().size() + fillerStor_.size());

  // add place instances
  for (auto pb_inst : pb_->placeInsts()) {
    auto [x_offset, y_offset]
        = calculatePlacementPerturbationOffset(dbu_per_micron);

    SoaRef<GCell> gCell = nbc_->pbToNb(pb_inst);
    if (pb_inst != gCell->insts()[0]) {
      // Only process the first cluster once
      continue;
    }

    for (SoaRef<Instance> inst : gCell->insts()) {
      if (!inst->isLocked()) {
        inst->setLocation(pb_inst->lx() + x_offset, pb_inst->ly() + y_offset);
      }
    }
    gCell->updateLocations();
    appendCellHandle({nbc_.get(), nbc_->getGCellIndex(gCell)});
    size_t gcells_index = nb_gcells_.size() - 1;
    db_inst_to_nb_index_[pb_inst->dbInst()] = gcells_index;
  }

  // add filler cells to gCells_
  for (size_t i = 0; i < fillerStor_.size(); ++i) {
    appendCellHandle({this, i});
    filler_stor_index_to_nb_index_[i] = nb_gcells_.size() - 1;
  }

  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             format_label_int,
             "FillerInit:NumGCells:",
             nb_gcells_.size());
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             format_label_int,
             "FillerInit:NumGNets:",
             nbc_->getGNets().size());
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             format_label_int,
             "FillerInit:NumGPins:",
             nbc_->getGPins().size());

  // initialize bin grid structure
  // send param into binGrid structure
  if (nbVars_.isSetBinCnt) {
    bg_.setBinCnt(nbVars_.binCntX, nbVars_.binCntY);
  }

  bg_.setPlacerBase(pb_);
  bg_.setLogger(log_);
  const odb::Rect& region_bbox = pb_->getRegionBBox();
  bg_.setRegionPoints(region_bbox.xMin(),
                      region_bbox.yMin(),
                      region_bbox.xMax(),
                      region_bbox.yMax());
  bg_.setBinTargetDensity(targetDensity_);

  // update binGrid info
  bg_.initBins();

  // Publish the bin size so the GUI placement density heat map can default its
  // grid to the one the placer optimized on. Region groups cover only part of
  // the core, so only the top-level region is representative.
  if (pb_->getGroup() == nullptr) {
    odb::dbBlock* block = pb_->db()->getChip()->getBlock();
    auto set_bin_size = [block](const char* name, int value) {
      auto* prop = odb::dbIntProperty::find(block, name);
      if (prop == nullptr) {
        odb::dbIntProperty::create(block, name, value);
      } else {
        prop->setValue(value);
      }
    };
    set_bin_size("gpl_bin_size_x", std::lround(bg_.getBinSizeX()));
    set_bin_size("gpl_bin_size_y", std::lround(bg_.getBinSizeY()));
  }

#ifdef ENABLE_GPU
  // Per-region FFT field Views. One per placement region so concurrent
  // regions in the Nesterov loop never clobber each other's bin buffers.
  // Created only on the GPU path (device_state non-null iff gpuEnabled()).
  if (nbc_->getDeviceState()) {
    region_density_field_ = std::make_unique<RegionDensityField>(bg_);
    // The GPU density-gradient / FFT factories select the GPU backend only
    // when a region field with numBins() > 0 is present; otherwise they fall
    // back to CPU. On the GPU path that fallback would be a silent
    // half-on-CPU misconfiguration, so fail loudly if the region's bin grid
    // came out empty.
    if (region_density_field_->numBins() == 0) {
      const std::string region_name
          = pb_->getGroup() ? pb_->getGroup()->getName() : "top-level";
      log_->error(GPL,
                  331,
                  "GPU placement is enabled but region '{}' has an empty bin "
                  "grid; the density solve cannot run on the device.",
                  region_name);
    }
  }
#endif

  // initialize fft structrue based on bins
  std::unique_ptr<FFT> fft(new FFT(bg_.getBinCntX(),
                                   bg_.getBinCntY(),
                                   bg_.getBinSizeX(),
                                   bg_.getBinSizeY(),
                                   region_density_field_.get()));

  fft_ = std::move(fft);
  debugPrint(log_, GPL, "init", 1, "FFT backend: {}", fft_->getBackendName());

  // update densitySize and densityScale in each gCell. With the GPU path on,
  // this also pushes the per-inst density params to the (now construction-time
  // allocated) DeviceState views.
  updateDensitySize();

  BackendContext nb_ctx;
  nb_ctx.nb = this;
  nb_ctx.device_state = nbc_->getDeviceState();
  nb_ctx.region_field = region_density_field_.get();
  density_grad_backend_ = makeDensityGradientBackend(nb_ctx);
  debugPrint(log_,
             GPL,
             "init",
             1,
             "Density gradient backend: {}",
             density_grad_backend_->name());

  checkConsistency();
}

// virtual filler GCells
void NesterovBase::initFillerGCells()
{
  dbBlock* block = pb_->db()->getChip()->getBlock();
  // extract average dx/dy in range (10%, 90%)
  std::vector<int> dxStor;
  std::vector<int> dyStor;

  dxStor.reserve(pb_->placeInsts().size());
  dyStor.reserve(pb_->placeInsts().size());
  for (auto placeInst : pb_->placeInsts()) {
    dxStor.push_back(placeInst->dx());
    dyStor.push_back(placeInst->dy());
  }

  // sort
  std::sort(dxStor.begin(), dxStor.end());
  std::sort(dyStor.begin(), dyStor.end());

  // average from (10 - 90%) .
  int64_t dxSum = 0, dySum = 0;

  int minIdx = dxStor.size() * 0.05;
  int maxIdx = dxStor.size() * 0.95;

  // when #instances are too small,
  // extracts average values in whole ranges.
  if (minIdx == maxIdx) {
    minIdx = 0;
    maxIdx = dxStor.size();
  }

  // This should never happen (implies no placeable insts) but it
  // quiets clang-tidy.
  if (maxIdx == minIdx) {
    return;
  }

  for (int i = minIdx; i < maxIdx; i++) {
    dxSum += dxStor[i];
    dySum += dyStor[i];
  }

  // the avgDx and avgDy will be used as filler cells'
  // width and height
  fillerDx_ = static_cast<int>(dxSum / (maxIdx - minIdx));
  fillerDy_ = static_cast<int>(dySum / (maxIdx - minIdx));

  int64_t region_area = pb_->getRegionArea();
  whiteSpaceArea_ = region_area - pb_->nonPlaceInstsArea();

  // if(pb_->group() == nullptr) {
  //   // nonPlaceInstsArea should not have density downscaling!!!
  //   whiteSpaceArea_ = coreArea - pb_->nonPlaceInstsArea();
  // } else {
  //   int64_t domainArea = 0;
  //   for(auto boundary: pb_->group()->getRegion()->getBoundaries()) {
  //     domainArea += boundary->getBox().area();
  //   }
  //   whiteSpaceArea_ = domainArea - pb_->nonPlaceInstsArea();
  // }

  float tmp_targetDensity
      = static_cast<float>(stdInstsArea_)
            / static_cast<float>(whiteSpaceArea_ - macroInstsArea_)
        + 0.01;
  // targetDensity initialize
  if (nbVars_.useUniformTargetDensity) {
    targetDensity_ = tmp_targetDensity;
  } else {
    targetDensity_ = nbVars_.targetDensity;
  }

  const int64_t nesterovInstanceArea = getNesterovInstsArea();

  uniformTargetDensity_ = static_cast<float>(nesterovInstanceArea)
                          / static_cast<float>(whiteSpaceArea_);
  uniformTargetDensity_ = ceilf(uniformTargetDensity_ * 100) / 100;

  if (nbVars_.compactDensityCap > 0.0f) {
    targetDensity_ = std::clamp(
        std::max({nbVars_.compactDensityCap, targetDensity_, uniformTargetDensity_}),
        0.10f,
        0.95f);
    bg_.setCompactDensityCapMode(true);
    log_->info(GPL,
               335,
               "Compact density cap active: cap={:.3f}, util={:.3f} "
               "(perimeter-biased charge-neutral fillers)",
               targetDensity_,
               uniformTargetDensity_);
  }

  // TODO density screening
  movableArea_ = whiteSpaceArea_ * targetDensity_;

  totalFillerArea_ = movableArea_ - nesterovInstanceArea;

  if (totalFillerArea_ < 0) {
    log_->warn(GPL,
               302,
               "Target density {:.4f} is too low for the available free area.\n"
               "Automatically adjusting to uniform density {:.4f}.",
               targetDensity_,
               uniformTargetDensity_);
    targetDensity_ = uniformTargetDensity_;
    movableArea_ = whiteSpaceArea_ * targetDensity_;
    totalFillerArea_ = movableArea_ - nesterovInstanceArea;
  }

  // limit filler cells
  const double limit_filler_ratio = 10;
  const double filler_scale_factor = std::sqrt(
      totalFillerArea_ / (limit_filler_ratio * nesterovInstanceArea));
  if (filler_scale_factor > 1.0) {
    debugPrint(log_,
               GPL,
               "FillerInit",
               1,
               "InitialFillerCellSize {} {}",
               fillerDx_,
               fillerDy_);

    // TODO reference region area, not die here
    const double max_edge_fillers = 1024;
    const int max_filler_x = std::max(
        static_cast<int>(pb_->getDie().coreDx() / max_edge_fillers), fillerDx_);
    const int max_filler_y = std::max(
        static_cast<int>(pb_->getDie().coreDy() / max_edge_fillers), fillerDy_);
    debugPrint(log_,
               GPL,
               "FillerInit",
               1,
               "FillerCellMaxSize {} {}",
               max_filler_x,
               max_filler_y);

    debugPrint(log_,
               GPL,
               "FillerInit",
               1,
               "FillerCellScaleFactor {:.4f}",
               filler_scale_factor);

    fillerDx_ *= filler_scale_factor;
    fillerDy_ *= filler_scale_factor;

    fillerDx_ = std::min(fillerDx_, max_filler_x);
    fillerDy_ = std::min(fillerDy_, max_filler_y);
  }

  const int fillerCnt = static_cast<int>(
      totalFillerArea_ / static_cast<int64_t>(fillerDx_ * fillerDy_));

  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "Region Area {}",
             block->dbuAreaToMicrons(region_area));
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "nesterovInstsArea {}",
             block->dbuAreaToMicrons(nesterovInstanceArea));
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "WhiteSpaceArea {}",
             block->dbuAreaToMicrons(whiteSpaceArea_));
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "MovableArea {}",
             block->dbuAreaToMicrons(movableArea_));
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "TotalFillerArea {}",
             block->dbuAreaToMicrons(totalFillerArea_));
  debugPrint(log_, GPL, "FillerInit", 1, "NumFillerCells {}", fillerCnt);
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "FillerCellArea {}",
             block->dbuAreaToMicrons(getFillerCellArea()));
  debugPrint(log_,
             GPL,
             "FillerInit",
             1,
             "FillerCellSize {} {}",
             block->dbuToMicrons(fillerDx_),
             block->dbuToMicrons(fillerDy_));

  //
  // mt19937 supports huge range of random values.
  // rand()'s RAND_MAX is only 32767.
  //
  boost::random::mt19937 randVal(0);
  fillerStor_.reserve(fillerCnt);
  for (int i = 0; i < fillerCnt; i++) {
    // instability problem between g++ and clang++!
    auto randX = randVal();
    auto randY = randVal();

    // Use group region bounding box
    const odb::Rect& region_bbox = pb_->getRegionBBox();
    int region_dx = region_bbox.dx();
    int region_dy = region_bbox.dy();
    int region_lx = region_bbox.xMin();
    int region_ly = region_bbox.yMin();

    // place filler cells on random coordi and
    // set size as avgDx and avgDy
    GCell filler_gcell(((randX % region_dx) + region_lx),
                       ((randY % region_dy) + region_ly),
                       fillerDx_,
                       fillerDy_,
                       filler_columns_);

    fillerStor_.push_back(std::move(filler_gcell));
  }
  // totalFillerArea_ = fillerStor_.size() * getFillerCellArea();
  initial_filler_area_ = totalFillerArea_;
}

void NesterovBase::setIoPins(std::unique_ptr<IoPinBase> io_pins)
{
  io_ = std::move(io_pins);
}

void NesterovBase::updateDbIoPins()
{
  if (io_) {
    io_->updateDb();
  }
}

void NesterovBase::refreshIoPins()
{
  if (io_) {
    io_->refreshGPins();
  }
}

NesterovBase::~NesterovBase() = default;

// gcell update
void NesterovBase::updateGCellCenterLocation(const PointColumns& coordis)
{
  for (int idx = 0; idx < coordis.size(); ++idx) {
    nb_gcells_[idx]->setCenterLocation(coordis[idx].x, coordis[idx].y);
  }
#ifdef ENABLE_GPU
  if (nbc_->getDeviceState()) {
    nbc_->getDeviceState()->invalidateCoords();
  }
#endif
}

void NesterovBase::appendCellHandle(GCellHandle handle)
{
  nb_gcells_.push_back(handle);
  kernel_rows_dirty_ = true;
}

void NesterovBase::eraseCellHandle(size_t index)
{
  if (index != nb_gcells_.size() - 1) {
    std::swap(nb_gcells_[index], nb_gcells_.back());
  }
  nb_gcells_.pop_back();
  kernel_rows_dirty_ = true;
}

void NesterovBase::rebindCellHandle(size_t index, GCellHandle handle)
{
  nb_gcells_[index] = handle;
  kernel_rows_dirty_ = true;
}

void NesterovBase::checkColumnState()
{
  std::vector<bool> seen(nb_gcells_.size(), false);
  for (const auto& list : kernel_rows_) {
    if (list.rows.size() != list.indices.size()) {
      throw std::logic_error("GPL row/index map sizes differ");
    }
    for (size_t k = 0; k < list.rows.size(); ++k) {
      const size_t i = list.indices[k];
      if (i >= nb_gcells_.size() || seen[i]) {
        throw std::logic_error("GPL row/index map is not a permutation");
      }
      seen[i] = true;
      const GCell& cell = *nb_gcells_[i];
      const auto& row = cell.numericRow();
      const auto& insts = cell.insts();
      const CellKind kind = insts.empty()              ? CellKind::kFiller
                            : insts.front()->isMacro() ? CellKind::kMacro
                                                       : CellKind::kStandard;
      const bool locked
          = std::any_of(insts.begin(), insts.end(), [](SoaRef<Instance> inst) {
              return inst->isLocked();
            });
      if (&row.storage() != list.columns || row.slot() != list.rows[k]
          || row.get<GCellColumns::kind>() != kind
          || static_cast<bool>(row.get<GCellColumns::locked>()) != locked) {
        throw std::logic_error("GPL cached columns differ from live topology");
      }
    }
  }
  if (std::find(seen.begin(), seen.end(), false) != seen.end()) {
    throw std::logic_error("GPL row/index map omits cells");
  }
}

const std::vector<GCellRowList>& NesterovBase::kernelRows()
{
  if (kernel_rows_dirty_) {
    kernel_rows_.clear();
    for (size_t i = 0; i < nb_gcells_.size(); ++i) {
      auto cell_view = *nb_gcells_[i];
      auto& row = cell_view.numericRow();
      auto* columns = &row.storage();
      auto it = std::find_if(
          kernel_rows_.begin(), kernel_rows_.end(), [&](const auto& list) {
            return list.columns == columns;
          });
      if (it == kernel_rows_.end()) {
        kernel_rows_.push_back({columns, {}, {}});
        it = std::prev(kernel_rows_.end());
      }
      it->rows.push_back(row.slot());
      it->indices.push_back(i);
    }
    kernel_rows_dirty_ = false;
  }
  if (log_->debugCheck(GPL, "checkConsistency", 1)) {
    checkColumnState();
  }
  return kernel_rows_;
}

void NesterovBase::updateGCellDensityCenterLocation(const PointColumns& coordis)
{
  for (const auto& cells : kernelRows()) {
    auto& c = *cells.columns;
    auto& lx = c.column<GCellColumns::dLx>();
    auto& ly = c.column<GCellColumns::dLy>();
    auto& ux = c.column<GCellColumns::dUx>();
    auto& uy = c.column<GCellColumns::dUy>();
#pragma omp parallel for num_threads(nbc_->getNumThreads())
    for (size_t k = 0; k < cells.rows.size(); ++k) {
      const size_t r = cells.rows[k], i = cells.indices[k];
      const int hx = (ux[r] - lx[r]) / 2, hy = (uy[r] - ly[r]) / 2;
      const int cx = coordis.x()[i], cy = coordis.y()[i];
      lx[r] = cx - hx;
      ux[r] = cx + hx;
      ly[r] = cy - hy;
      uy[r] = cy + hy;
    }
    if (cells.columns != filler_columns_.get()) {
      nbc_->updateDensityPinLocations(cells);
    }
  }
  if (io_) {
    io_->placeGPins(&coordis == &prevSLPCoordi_   ? IoPinBase::Iterate::kPrev
                    : &coordis == &nextSLPCoordi_ ? IoPinBase::Iterate::kNext
                                                  : IoPinBase::Iterate::kCur);
  }
#ifdef ENABLE_GPU
  int scatter_threads = 1;
  // Host coords changed — the device copy is no longer authoritative until
  // the next commitCoordsToDeviceState (sticky-freshness contract).
  if (nbc_->getDeviceState()) {
    nbc_->getDeviceState()->invalidateCoords();
  }
  // Only the device build takes the flat-buffer scatter, which is
  // thread-order-dependent; without a device it stays serial.
  if (nb_device_ctx_ != nullptr) {
    scatter_threads = static_cast<int>(nbc_->getNumThreads());
  }
#else
  // Order-independent in place (integer accumulators, truncated addends), so
  // threading it does not change the result. Use the same thread count as
  // the coordinate, pin, overflow and gradient loops.
  const int scatter_threads = static_cast<int>(nbc_->getNumThreads());
#endif
  bg_.updateBinsGCellDensityArea(nb_gcells_, kernelRows(), scatter_threads);
}

void NesterovBase::setTargetDensity(float density)
{
  assert(omp_get_thread_num() == 0);
  targetDensity_ = density;
  bg_.setBinTargetDensity(density);
#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (auto bin : getBins()) {
    bin.setBinTargetDensity(density);
  }
  // update nonPlaceArea's target denstiy
  bg_.updateBinsNonPlaceArea();
}

void NesterovBase::checkConsistency()
{
  if (!log_->debugCheck(GPL, "checkConsistency", 1)) {
    return;
  }
  (void) kernelRows();
  const auto block = pb_->db()->getChip()->getBlock();
  const int64_t tolerance = 10000;

  const int64_t expected_white_space
      = pb_->getDie().coreArea() - pb_->nonPlaceInstsArea();
  if (std::abs(whiteSpaceArea_ - expected_white_space) > tolerance) {
    log_->warn(utl::GPL, 319, "Inconsistent white space area");
    log_->report(
        "whiteSpaceArea_: {} (expected:{}) | coreArea: {}, "
        "nonPlaceInstsArea: {}",
        block->dbuAreaToMicrons(whiteSpaceArea_),
        block->dbuAreaToMicrons(expected_white_space),
        block->dbuAreaToMicrons(pb_->getDie().coreArea()),
        block->dbuAreaToMicrons(pb_->nonPlaceInstsArea()));
  }


  const int64_t expected_movable_area = whiteSpaceArea_ * targetDensity_;
  if (std::abs(movableArea_ - expected_movable_area) > tolerance) {
    log_->warn(utl::GPL, 320, "Inconsistent movable area 1");
    log_->report(
        "movableArea_: {} (expected:{}) | whiteSpaceArea_: {}, "
        "targetDensity_: {}",
        block->dbuAreaToMicrons(movableArea_),
        block->dbuAreaToMicrons(expected_movable_area),
        block->dbuAreaToMicrons(whiteSpaceArea_),
        targetDensity_);
  }

  const int64_t expected_filler_area = movableArea_ - getNesterovInstsArea();
  if (std::abs(totalFillerArea_ - expected_filler_area) > tolerance) {
    log_->warn(utl::GPL, 321, "Inconsistent filler area");
    log_->report(
        "totalFillerArea_: {} (expected:{}) | movableArea_: {}, "
        "getNesterovInstsArea_: {}",
        block->dbuAreaToMicrons(totalFillerArea_),
        block->dbuAreaToMicrons(expected_filler_area),
        block->dbuAreaToMicrons(movableArea_),
        block->dbuAreaToMicrons(getNesterovInstsArea()));
  }

  float expected_density = movableArea_ * 1.0 / whiteSpaceArea_;
  float density_diff = std::abs(targetDensity_ - expected_density);
  if (density_diff > 1e-6) {
    log_->warn(utl::GPL, 322, "Inconsistent target density");
    log_->report(
        "targetDensity_: {} (expected:{}) | movableArea_: {}, "
        "whiteSpaceArea_: {}",
        targetDensity_,
        expected_density,
        block->dbuAreaToMicrons(movableArea_),
        block->dbuAreaToMicrons(whiteSpaceArea_));
  }
}

int NesterovBase::getBinCntX() const
{
  return bg_.getBinCntX();
}

int NesterovBase::getBinCntY() const
{
  return bg_.getBinCntY();
}

double NesterovBase::getBinSizeX() const
{
  return bg_.getBinSizeX();
}

double NesterovBase::getBinSizeY() const
{
  return bg_.getBinSizeY();
}

int64_t NesterovBase::getOverflowArea() const
{
  return bg_.getOverflowArea();
}

int64_t NesterovBase::getOverflowAreaUnscaled() const
{
  return bg_.getOverflowAreaUnscaled();
}

int NesterovBase::getFillerDx() const
{
  return fillerDx_;
}

int NesterovBase::getFillerDy() const
{
  return fillerDy_;
}

int NesterovBase::getFillerCnt() const
{
  return static_cast<int>(fillerStor_.size());
}

int64_t NesterovBase::getFillerCellArea() const
{
  return static_cast<int64_t>(fillerDx_) * static_cast<int64_t>(fillerDy_);
}

SoaRef<GCell> NesterovBase::getFillerGCell(size_t index)
{
  if (index >= fillerStor_.size()) {
    log_->error(
        utl::GPL,
        314,
        "getFillerGCell: index {} out of bounds (fillerStor_.size() = {}).",
        index,
        fillerStor_.size());
  }
  return fillerStor_.ref(index);
}

int64_t NesterovBase::getWhiteSpaceArea() const
{
  return whiteSpaceArea_;
}

int64_t NesterovBase::getMovableArea() const
{
  return movableArea_;
}

int64_t NesterovBase::getTotalFillerArea() const
{
  return totalFillerArea_;
}

int64_t NesterovBase::getNesterovInstsArea() const
{
  return stdInstsArea_
         + static_cast<int64_t>(
             std::round(pb_->macroInstsArea() * targetDensity_));
}

int64_t NesterovBase::getInflationArea() const
{
  int64_t area = 0;
  for (const auto& cell : nb_gcells_) {
    if (cell->isStdInstance()) {
      area += cell->getInflationArea();
    } else if (cell->isMacroInstance()) {
      area += static_cast<int64_t>(
          std::round(cell->getInflationArea() * targetDensity_));
    }
  }
  return area;
}

float NesterovBase::getSumPhi() const
{
  return sumPhi_;
}

float NesterovBase::getUniformTargetDensity() const
{
  return uniformTargetDensity_;
}

float NesterovBase::estimateTargetDensity(float overflow)
{
  if (getNesterovInstsArea() == 0) {
    return uniformTargetDensity_;
  }

  // Populates each bin's placed-instance area
  bg_.updateBinsGCellDensityArea(
      nb_gcells_, kernelRows(), static_cast<int>(nbc_->getNumThreads()));

  // Do a binary search to find the density value that results in the
  // target overflow.
  auto bins = bg_.getBinsConst();

  float min_density = uniformTargetDensity_;
  float max_density = 1.0;
  float current_density;
  float current_overflow;

  // 20 iterations should reach an error less than 1/2^20
  int max_iter = 20;
  for (int iter = 0; iter < max_iter; iter++) {
    debugPrint(log_,
               GPL,
               "estimateTargetDensity",
               1,
               "iter ({:}|{:})",
               iter,
               max_iter);
    current_density = (min_density + max_density) / 2;
    debugPrint(log_,
               GPL,
               "estimateTargetDensity",
               1,
               "current_density {:g} ({:g}, {:g})",
               current_density,
               min_density,
               max_density);
    float sum_overflow_area_unscaled = 0;
    for (auto bin : bins) {
      float non_place_area_unscaled = bin.getNonPlaceAreaUnscaled()
                                      / bin.getTargetDensity()
                                      * current_density;
      float scaled_bin_area = bin.getBinArea() * current_density;

      sum_overflow_area_unscaled
          += std::max(0.0f,
                      static_cast<float>(bin.getInstPlacedAreaUnscaled())
                          + non_place_area_unscaled - scaled_bin_area);
    }

    current_overflow = sum_overflow_area_unscaled / getNesterovInstsArea();
    debugPrint(log_,
               GPL,
               "estimateTargetDensity",
               1,
               "current_overflow {:10.9f}, sum_overflow_areaUnscaled "
               "{:13.9e}, getNesterovInstsArea(): {:13.9e}",
               current_overflow,
               sum_overflow_area_unscaled,
               static_cast<float>(getNesterovInstsArea()));
    if (std::abs(current_overflow - overflow) < 1e-6) {
      return current_density;
    }

    if (current_overflow < overflow) {
      max_density = current_density;
    } else {
      min_density = current_density;
    }
  }
  log_->warn(
      GPL,
      186,
      "Binary search didn't converge after {} iterations. The best density "
      "found was {:g}, with an overflow of {:6.5f}.",
      max_iter,
      current_density,
      current_overflow);
  return current_density;
}

float NesterovBase::initTargetDensity() const
{
  return nbVars_.targetDensity;
}

float NesterovBase::getTargetDensity() const
{
  return targetDensity_;
}

// update densitySize and densityScale in each gCell
void NesterovBase::updateDensitySize()
{
  assert(omp_get_thread_num() == 0);
#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (auto gCell : nb_gcells_) {
    float scaleX = 0, scaleY = 0;
    float densitySizeX = 0, densitySizeY = 0;
    if (gCell->dx() < REPLACE_SQRT2 * bg_.getBinSizeX()) {
      scaleX = static_cast<float>(gCell->dx())
               / static_cast<float>(REPLACE_SQRT2 * bg_.getBinSizeX());
      densitySizeX = REPLACE_SQRT2 * static_cast<float>(bg_.getBinSizeX());
    } else {
      scaleX = 1.0;
      densitySizeX = gCell->dx();
    }

    if (gCell->dy() < REPLACE_SQRT2 * bg_.getBinSizeY()) {
      scaleY = static_cast<float>(gCell->dy())
               / static_cast<float>(REPLACE_SQRT2 * bg_.getBinSizeY());
      densitySizeY = REPLACE_SQRT2 * static_cast<float>(bg_.getBinSizeY());
    } else {
      scaleY = 1.0;
      densitySizeY = gCell->dy();
    }

    gCell->setDensitySize(densitySizeX, densitySizeY);
    gCell->setDensityScale(scaleX * scaleY);
  }

#ifdef ENABLE_GPU
  // Keep the device-side per-cell density params (NB level and the
  // DeviceState inst mirror used by the legacy gather) in sync — routability
  // inflation and TD area changes funnel through this method. The DeviceState
  // inst-density views are allocated at construction, so this also handles
  // the first call during NesterovBase::init (which pushes the just-computed
  // params for this region's cells).
  if (nb_device_ctx_) {
    nb_device_ctx_->refreshCellDensityParams(nb_gcells_);
  }
  if (nbc_->getDeviceState()) {
    nbc_->getDeviceState()->refreshDensityParams(nbc_->getGCellStor());
  }
#endif
}

void NesterovBase::updateTimingDrivenDensity()
{
  updateAreas();
  // Macros contribute targetDensity * macro area to the density field.
  // Solve D * whitespace = std + fillers + D * macros for D.
  const int64_t available_area = getWhiteSpaceArea() - pb_->macroInstsArea();
  if (available_area <= 0) {
    // With only macros filling the region, the density equation holds for
    // the current density. Any other nonpositive-space case is unsatisfiable.
    if (available_area < 0 || stdInstsArea_ != 0 || getTotalFillerArea() != 0) {
      auto* block = pb_->db()->getChip()->getBlock();
      log_->error(GPL,
                  334,
                  "Cannot update timing-driven density in region '{}': "
                  "non-macro available area is {:.3f} um^2, standard-cell area "
                  "is {:.3f} um^2, and filler area is {:.3f} um^2.",
                  pb_->getGroup() ? pb_->getGroup()->getName() : "top-level",
                  block->dbuAreaToMicrons(available_area),
                  block->dbuAreaToMicrons(stdInstsArea_),
                  block->dbuAreaToMicrons(getTotalFillerArea()));
    }
  } else {
    // Preserve the placer's existing float rounding when no macros are present.
    // A one-ULP target change perturbs the subsequent optimization trajectory.
    setTargetDensity(static_cast<float>(stdInstsArea_ + getTotalFillerArea())
                     / static_cast<float>(available_area));
  }
  setMovableArea(getNesterovInstsArea() + getTotalFillerArea());
  updateDensitySize();
}

void NesterovBase::updateAreas()
{
  // bloating can change the following :
  // stdInstsArea and macroInstsArea
  stdInstsArea_ = macroInstsArea_ = 0;
  for (auto it = nb_gcells_.begin(); it < nb_gcells_.end(); ++it) {
    const SoaRef<GCell> gCell = *it;
    if (!gCell) {
      continue;
    }
    if (gCell->isMacroInstance()) {
      macroInstsArea_ += static_cast<int64_t>(gCell->dx())
                         * static_cast<int64_t>(gCell->dy());
    } else if (gCell->isStdInstance()) {
      stdInstsArea_ += static_cast<int64_t>(gCell->dx())
                       * static_cast<int64_t>(gCell->dy());
    }
  }
}

void NesterovBase::updateDensityCoordiLayoutInside(SoaRef<GCell> gCell)
{
  float targetLx = gCell->dLx();
  float targetLy = gCell->dLy();

  targetLx = std::max<float>(targetLx, bg_.lx());
  targetLy = std::max<float>(targetLy, bg_.ly());

  if (targetLx + gCell->dDx() > bg_.ux()) {
    targetLx = bg_.ux() - gCell->dDx();
  }

  if (targetLy + gCell->dDy() > bg_.uy()) {
    targetLy = bg_.uy() - gCell->dDy();
  }
  gCell->setDensityLocation(targetLx, targetLy);
}

float NesterovBase::getDensityCoordiLayoutInsideX(SoaRef<GCell> gCell,
                                                  float cx) const
{
  float adjVal = cx;
  // TODO will change base on each assigned binGrids.
  //
  if (cx - gCell->dDx() / 2.0f < bg_.lx()) {
    adjVal = bg_.lx() + gCell->dDx() / 2.0f;
  }
  if (cx + gCell->dDx() / 2.0f > bg_.ux()) {
    adjVal = bg_.ux() - gCell->dDx() / 2.0f;
  }
  return adjVal;
}

float NesterovBase::getDensityCoordiLayoutInsideY(SoaRef<GCell> gCell,
                                                  float cy) const
{
  float adjVal = cy;
  // TODO will change base on each assigned binGrids.
  //
  if (cy - gCell->dDy() / 2.0f < bg_.ly()) {
    adjVal = bg_.ly() + gCell->dDy() / 2.0f;
  }
  if (cy + gCell->dDy() / 2.0f > bg_.uy()) {
    adjVal = bg_.uy() - gCell->dDy() / 2.0f;
  }

  return adjVal;
}

FloatPoint NesterovBase::getDensityPreconditioner(SoaRef<GCell> gCell) const
{
  float areaVal
      = static_cast<float>(gCell->dx()) * static_cast<float>(gCell->dy());

  return FloatPoint(areaVal, areaVal);
}

// get GCells' electroFieldPair
// i.e. get DensityGradient with given GCell
FloatPoint NesterovBase::getDensityGradient(SoaRef<GCell> gCell) const
{
  const auto [x, y] = bg_.densityView().gather(densityRect(*gCell));
  return FloatPoint(x, y);
}

void NesterovBase::getDensityGradientsColumns(PointColumns& out)
{
  const auto grid = bg_.densityView();
  for (const auto& cells : kernelRows()) {
    const auto& c = *cells.columns;
    const auto& lx = c.column<GCellColumns::dLx>();
    const auto& ly = c.column<GCellColumns::dLy>();
    const auto& ux = c.column<GCellColumns::dUx>();
    const auto& uy = c.column<GCellColumns::dUy>();
    const auto& scale = c.column<GCellColumns::densityScale>();
#pragma omp parallel for num_threads(nbc_->getNumThreads())
    for (size_t k = 0; k < cells.rows.size(); ++k) {
      const size_t r = cells.rows[k], i = cells.indices[k];
      const auto [x, y] = grid.gather({lx[r], ly[r], ux[r], uy[r], scale[r]});
      out.x()[i] = x;
      out.y()[i] = y;
    }
  }
}

void NesterovBase::fillFillerDensityGradients(
    const std::vector<GCellHandle>& gCells,
    PointColumns& out) const
{
  // Bins' electrostatic fields are read-only here (updateDensityFieldBin ran
  // earlier this iteration) and each cell writes a distinct out[] slot, so the
  // loop is trivially parallel. Only fillers are computed; instance entries are
  // supplied by the caller from the device gather.
#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (size_t i = 0; i < gCells.size(); ++i) {
    if (gCells[i].isNesterovBaseCommon()) {
      continue;  // instance — caller already filled it
    }
    SoaRef<GCell> gc = gCells[i];
    out[i] = getDensityGradient(gc);
  }
}

// Density field calls
void NesterovBase::updateDensityFieldBin()
{
  assert(omp_get_thread_num() == 0);
  auto& columns = bg_.numericBins();
  // sumPhi (and thus the potential) is a debug-only metric — skip the
  // potential inverse DCT and reduction when updateNextIter debug is off.
  const bool want_sum_phi = log_->debugCheck(GPL, "updateNextIter", 1);
  fft_->setNumThreads(nbc_->getNumThreads());
  fft_->solveColumns(columns.column<BinColumns::density>(),
                     columns.column<BinColumns::electroPhi>(),
                     columns.column<BinColumns::electroFieldX>(),
                     columns.column<BinColumns::electroFieldY>(),
                     want_sum_phi);

  // update electroPhi and electroField
  // update sumPhi_ for nesterov loop
  sumPhi_ = 0;
  if (!want_sum_phi) {
    return;
  }
  const int nx = getBinCntX(), ny = getBinCntY();
#pragma omp parallel for num_threads(nbc_->getNumThreads()) \
    reduction(+ : sumPhi_)
  for (size_t legacy = 0; legacy < columns.column<BinColumns::density>().size();
       ++legacy) {
    const size_t b = (legacy % nx) * ny + legacy / nx;
    sumPhi_ += columns.at<BinColumns::electroPhi>(b)
               * static_cast<float>(columns.at<BinColumns::nonPlaceArea>(b)
                                    + columns.at<BinColumns::instPlacedArea>(b)
                                    + columns.at<BinColumns::fillerArea>(b));
  }
}

void NesterovBase::initDensity1()
{
  assert(omp_get_thread_num() == 0);
  const int gCellSize = nb_gcells_.size();
  curSLPCoordi_.resize(gCellSize, FloatPoint());
  curSLPWireLengthGrads_.resize(gCellSize, FloatPoint());
  curSLPDensityGrads_.resize(gCellSize, FloatPoint());
  curSLPSumGrads_.resize(gCellSize, FloatPoint());

  nextSLPCoordi_.resize(gCellSize, FloatPoint());
  nextSLPWireLengthGrads_.resize(gCellSize, FloatPoint());
  nextSLPDensityGrads_.resize(gCellSize, FloatPoint());
  nextSLPSumGrads_.resize(gCellSize, FloatPoint());

  prevSLPCoordi_.resize(gCellSize, FloatPoint());
  prevSLPWireLengthGrads_.resize(gCellSize, FloatPoint());
  prevSLPDensityGrads_.resize(gCellSize, FloatPoint());
  prevSLPSumGrads_.resize(gCellSize, FloatPoint());

  curCoordi_.resize(gCellSize, FloatPoint());
  nextCoordi_.resize(gCellSize, FloatPoint());

  initCoordi_.resize(gCellSize, FloatPoint());

  snapshotCoordi_.resize(gCellSize, FloatPoint());
  snapshotSLPCoordi_.resize(gCellSize, FloatPoint());
  snapshotSLPSumGrads_.resize(gCellSize, FloatPoint());
  snapshotPrevSLPSumGrads_.resize(gCellSize, FloatPoint());

#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (size_t idx = 0; idx < nb_gcells_.size(); ++idx) {
    const auto gCell = nb_gcells_[idx];
    updateDensityCoordiLayoutInside(gCell);

    curSLPCoordi_[idx] = prevSLPCoordi_[idx] = curCoordi_[idx]
        = initCoordi_[idx] = FloatPoint(gCell->dCx(), gCell->dCy());
  }

  // bin
  updateGCellDensityCenterLocation(curSLPCoordi_);

  prev_hpwl_ = nbc_->getHpwl();

  // FFT update
  updateDensityFieldBin();

  baseWireLengthCoef_
      = npVars_->initWireLengthCoef
        / (static_cast<float>(getBinSizeX() + getBinSizeY()) * 0.5);

  sum_overflow_ = static_cast<float>(getOverflowArea())
                  / static_cast<float>(getNesterovInstsArea());

  sum_overflow_unscaled_ = static_cast<float>(getOverflowAreaUnscaled())
                           / static_cast<float>(getNesterovInstsArea());

  rebuildNbDeviceCtx();
}

void NesterovBase::rebuildNbDeviceCtx()
{
#ifdef ENABLE_GPU
  if (!nbc_->getDeviceState()) {
    return;
  }
  // The IO pin step reads the host pin positions every iteration. Stay
  // host-resident.
  if (io_) {
    log_->warn(GPL,
               176,
               "Concurrent IO placement is not supported on the GPU "
               "coordinate path; keeping placement coordinates host-resident.");
    nb_device_ctx_.reset();
    use_device_density_ = false;
    host_coords_fresh_ = true;
    return;
  }
  // TD / routability keep coords and grads host-resident (no device context):
  // their boundary events (repair callbacks, filler cut/restore, single-cell
  // updates) mutate the host arrays mid-run, and rebuilding a context from them
  // would have to round-trip every device array at each boundary to avoid
  // clobbering live momentum state. Heavy kernels (HPWL, WA gradient, density
  // gather) still run on the GPU via the DeviceState-backed backends.
  if (npVars_->timingDrivenMode || npVars_->routability_driven_mode) {
    nb_device_ctx_.reset();
    use_device_density_ = false;
    host_coords_fresh_ = true;
    return;
  }
  // Always reconstruct: sized to nb_gcells_.size(). Cheap relative to the
  // host-side resize work the callers already do, and cutFillerCells /
  // restoreRemovedFillers depend on the rebuild to keep the GPU path live
  // (otherwise the next nb_device_ctx_ guard falls through to CPU silently).
  nb_device_ctx_ = std::make_unique<NesterovDeviceContext>(nb_gcells_, bg_);
  nb_device_ctx_->syncCoordsToDevice(curSLPCoordi_,
                                     prevSLPCoordi_,
                                     curCoordi_,
                                     curSLPSumGrads_,
                                     prevSLPSumGrads_);
  commitCoordsToDeviceState(SlpSlot::Cur);
  host_coords_fresh_ = true;

  // Device-resident density pipeline (scatter + Poisson + gather on
  // device, no per-iteration host round-trip). The TD / routability modes
  // still rely on host-side grads and bins (single-cell callback updates,
  // filler cut/restore), so they keep the host-staged pipeline.
  const char* host_density_env = std::getenv("GPL_GPU_HOST_DENSITY");
  use_device_density_ = !npVars_->timingDrivenMode
                        && !npVars_->routability_driven_mode
                        && !(nbVars_.compactDensityCap > 0.0f)
                        && !(host_density_env && host_density_env[0] == '1');
#endif
}

void NesterovBase::pullCoordsFromDevice()
{
#ifdef ENABLE_GPU
  if (!nb_device_ctx_ || host_coords_fresh_) {
    return;
  }
  // The hot loop's rotateForNextIter has already run, so the device "cur"
  // slots hold the latest accepted iteration. prevSLP is pulled too —
  // revertToSnapshot pushes it back to device and CPU semantics expect the
  // live (pre-revert) values there, not stale ones.
  nb_device_ctx_->syncCurCoordsToHost(curSLPCoordi_, curCoordi_);
  nb_device_ctx_->syncPrevSLPToHost(prevSLPCoordi_);
  // Host GCell density centers follow the last scattered coords, which on
  // the CPU path are the curSLP coords after rotation.
#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (size_t idx = 0; idx < nb_gcells_.size(); ++idx) {
    nb_gcells_[idx]->setDensityCenterLocation(curSLPCoordi_[idx].x,
                                              curSLPCoordi_[idx].y);
  }
  host_coords_fresh_ = true;
#endif
}

void NesterovBase::pullSlpFromDevice()
{
#ifdef ENABLE_GPU
  // On the GPU path updateGradients writes sum-grads only to device; the
  // host vectors stay at zero. With the device-resident density pipeline the
  // coord vectors are stale too — refresh them first.
  if (nb_device_ctx_) {
    pullCoordsFromDevice();
    nb_device_ctx_->syncCurSumGradsToHost(curSLPSumGrads_);
    nb_device_ctx_->syncPrevSumGradsToHost(prevSLPSumGrads_);
  }
#endif
}

void NesterovBase::commitCoordsToDeviceState(SlpSlot source)
{
#ifdef ENABLE_GPU
  if (!nb_device_ctx_) {
    return;
  }
  nb_device_ctx_->scatterToDeviceState(nbc_->getDeviceState(), source);
  nbc_->getDeviceState()->updatePinLocations();
  nbc_->getDeviceState()->markCoordsFresh();
#else
  (void) source;
#endif
}

void NesterovBase::updateDensityPenaltyFromRatio(float factor)
{
  densityPenalty_ = (densityGradSum_ != 0)
                        ? (wireLengthGradSum_ / densityGradSum_) * factor
                        : factor;
}

float NesterovBase::initDensity2(float wlCoeffX, float wlCoeffY)
{
  if (wireLengthGradSum_ == 0) {
    densityPenalty_ = npVars_->initDensityPenalty;
    nbUpdatePrevGradient(wlCoeffX, wlCoeffY);
  }

  if (wireLengthGradSum_ != 0) {
    updateDensityPenaltyFromRatio(npVars_->initDensityPenalty);
  }

  sum_overflow_ = static_cast<float>(getOverflowArea())
                  / static_cast<float>(getNesterovInstsArea());

  sum_overflow_unscaled_ = static_cast<float>(getOverflowAreaUnscaled())
                           / static_cast<float>(getNesterovInstsArea());

  stepLength_ = getStepLength(
      prevSLPCoordi_, prevSLPSumGrads_, curSLPCoordi_, curSLPSumGrads_);

  return stepLength_;
}

float NesterovBase::getStepLength(const PointColumns& prevSLPCoordi_,
                                  const PointColumns& prevSLPSumGrads_,
                                  const PointColumns& curSLPCoordi_,
                                  const PointColumns& curSLPSumGrads_)
{
#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    const bool a_is_prev = (&prevSLPCoordi_ == &this->prevSLPCoordi_);
    const SlpSlot coord_a = a_is_prev ? SlpSlot::Prev : SlpSlot::Cur;
    const SumGradSlot grad_a = a_is_prev ? SumGradSlot::Prev : SumGradSlot::Cur;
    const bool b_is_cur = (&curSLPCoordi_ == &this->curSLPCoordi_);
    const SlpSlot coord_b = b_is_cur ? SlpSlot::Cur : SlpSlot::Next;
    const SumGradSlot grad_b = b_is_cur ? SumGradSlot::Cur : SumGradSlot::Next;

    coordiDistance_ = nb_device_ctx_->getDistance(coord_a, coord_b);
    gradDistance_ = nb_device_ctx_->getDistance(grad_a, grad_b);
    debugPrint(log_,
               GPL,
               "getStepLength",
               1,
               "CoordinateDis {:g}, GradientDist {:g}, StepLength: {:g}",
               coordiDistance_,
               gradDistance_,
               stepLength_);
    return coordiDistance_ / gradDistance_;
  }
#endif

  coordiDistance_ = getDistance(
      prevSLPCoordi_, curSLPCoordi_, distance_scratch_, nbc_->getNumThreads());
  gradDistance_ = getDistance(prevSLPSumGrads_,
                              curSLPSumGrads_,
                              distance_scratch_,
                              nbc_->getNumThreads());
  debugPrint(log_,
             GPL,
             "getStepLength",
             1,
             "CoordinateDis {:g}, GradientDist {:g}, StepLength: {:g}",
             coordiDistance_,
             gradDistance_,
             stepLength_);

  return coordiDistance_ / gradDistance_;
}

template <bool GatherDensity>
void NesterovBase::combineGradientsColumns(PointColumns& sumGrads,
                                           const PointColumns& wireLengthGrads,
                                           PointColumns& densityGrads)
{
  // Fields are fixed for this iteration. CPU-only builds can gather and
  // precondition each cell together; device builds retain backend dispatch.
  const auto grid = bg_.densityView();
  for (const auto& cells : kernelRows()) {
    const auto& c = *cells.columns;
    const auto& lx = c.column<GCellColumns::lx>();
    const auto& ly = c.column<GCellColumns::ly>();
    const auto& ux = c.column<GCellColumns::ux>();
    const auto& uy = c.column<GCellColumns::uy>();
    const auto& pins = c.column<GCellColumns::gPins>();
    const auto& dlx = c.column<GCellColumns::dLx>();
    const auto& dly = c.column<GCellColumns::dLy>();
    const auto& dux = c.column<GCellColumns::dUx>();
    const auto& duy = c.column<GCellColumns::dUy>();
    const auto& scale = c.column<GCellColumns::densityScale>();
    const auto& wx = wireLengthGrads.x();
    const auto& wy = wireLengthGrads.y();
    auto& dx = densityGrads.x();
    auto& dy = densityGrads.y();
    auto& sx = sumGrads.x();
    auto& sy = sumGrads.y();
#pragma omp parallel for num_threads(nbc_->getNumThreads())
    for (size_t j = 0; j < cells.rows.size(); ++j) {
      const size_t r = cells.rows[j], i = cells.indices[j];
      if constexpr (GatherDensity) {
        const auto [x, y]
            = grid.gather({dlx[r], dly[r], dux[r], duy[r], scale[r]});
        dx[i] = x;
        dy[i] = y;
      }
      const float area = static_cast<float>(ux[r] - lx[r])
                         * static_cast<float>(uy[r] - ly[r]);
      const float pin_count = pins[r].size();
      const float preconditioner
          = std::max(pin_count + densityPenalty_ * area,
                     NesterovPlaceVars::minPreconditioner);
      sx[i] = wx[i] + densityPenalty_ * dx[i];
      sy[i] = wy[i] + densityPenalty_ * dy[i];
      sx[i] /= preconditioner;
      sy[i] /= preconditioner;
    }
  }
}

// to execute following function,
//
// nb_->updateGCellDensityCenterLocation(coordi); // bin update
// nb_->updateDensityFieldBin(); // bin Field update
//
// nb_->updateWireLengthForceWA(wireLengthCoefX_, wireLengthCoefY_); // WL
// update
//
void NesterovBase::updateGradients(PointColumns& sumGrads,
                                   PointColumns& wireLengthGrads,
                                   PointColumns& densityGrads,
                                   float wlCoeffX,
                                   float wlCoeffY)
{
  assert(omp_get_thread_num() == 0);
  if (isConverged_) {
    return;
  }

  wireLengthGradSum_ = 0;
  densityGradSum_ = 0;

  float gradSum = 0;

  debugPrint(
      log_, GPL, "updateGrad", 1, "DensityPenalty: {:g}", densityPenalty_);

  (void) wlCoeffX;
  (void) wlCoeffY;

#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    SumGradSlot target = SumGradSlot::Cur;
    SlpSlot coord_slot = SlpSlot::Cur;
    if (&sumGrads == &prevSLPSumGrads_) {
      target = SumGradSlot::Prev;
      coord_slot = SlpSlot::Prev;
    } else if (&sumGrads == &nextSLPSumGrads_) {
      target = SumGradSlot::Next;
      coord_slot = SlpSlot::Next;
    }

    if (use_device_density_) {
      // Fully device-resident: K5 WL gather (no host copy), NB-level
      // density gather over all cells (fillers included) straight into
      // d_density_grad_*. The host wireLengthGrads/densityGrads vectors
      // stay untouched — their only GPU-path consumers are the
      // TD/routability callbacks, and those modes disable this pipeline.
      nbc_->prepareDeviceWlGradients();
      nb_device_ctx_->scatterWLGradsToNB(nbc_->getDeviceState());
      nb_device_ctx_->densityGatherToNB(region_density_field_.get(),
                                        coord_slot);
    } else {
      // Host-staged: bulk-fetch into the host vectors (also keeps the
      // TD/routability single-cell callbacks fed), then push back.
      nbc_->getAllWireLengthGradientsWA(nb_gcells_, wireLengthGrads);
      density_grad_backend_->getCellGradients(nb_gcells_, densityGrads);
      nb_device_ctx_->scatterWLGradsToNB(nbc_->getDeviceState());
      nb_device_ctx_->pushDensityGradsFromHost(densityGrads);
    }
    nb_device_ctx_->gradCombine(densityPenalty_,
                                NesterovPlaceVars::minPreconditioner,
                                target,
                                wireLengthGradSum_,
                                densityGradSum_);

    debugPrint(log_,
               GPL,
               "updateGrad",
               1,
               "WireLengthGradSum: {:g}",
               wireLengthGradSum_);
    debugPrint(
        log_, GPL, "updateGrad", 1, "DensityGradSum: {:g}", densityGradSum_);
    return;
  }
#endif

  // Wirelength forces and the density field have already been updated.
  // Fetch wirelength gradients before the CPU density/combination pass.
  nbc_->getAllWireLengthGradientsWA(nb_gcells_, wireLengthGrads);

  // CPU gather and preconditioning share one cell traversal. Keep density
  // columns populated for timing/routability callbacks and native-order sums.
#ifndef ENABLE_GPU
  combineGradientsColumns<true>(sumGrads, wireLengthGrads, densityGrads);
#else
  density_grad_backend_->getCellGradients(nb_gcells_, densityGrads);
  combineGradientsColumns<false>(sumGrads, wireLengthGrads, densityGrads);
#endif
  const size_t numGCells = nb_gcells_.size();
  const bool need_grad_sum = log_->debugCheck(GPL, "updateGrad", 1);
  const int threads = nbc_->getNumThreads();

  // Fixed-block deterministic parallel reduction (invariant to thread count).
  constexpr size_t kBlock = 1024;
  const size_t num_blocks = (numGCells + kBlock - 1) / kBlock;
  if (num_blocks >= 4) {
    std::vector<float> wl_blocks(num_blocks, 0.0f);
    std::vector<float> den_blocks(num_blocks, 0.0f);
    std::vector<float> grad_blocks(need_grad_sum ? num_blocks : 0, 0.0f);
#pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1)
    for (size_t blk = 0; blk < num_blocks; ++blk) {
      const size_t begin = blk * kBlock;
      const size_t end = std::min(begin + kBlock, numGCells);
      float wl_local = 0.0f;
      float den_local = 0.0f;
      float grad_local = 0.0f;
      for (size_t i = begin; i < end; ++i) {
        wl_local += std::fabs(wireLengthGrads[i].x);
        wl_local += std::fabs(wireLengthGrads[i].y);
        den_local += std::fabs(densityGrads[i].x);
        den_local += std::fabs(densityGrads[i].y);
        if (need_grad_sum) {
          grad_local += std::fabs(sumGrads[i].x) + std::fabs(sumGrads[i].y);
        }
      }
      wl_blocks[blk] = wl_local;
      den_blocks[blk] = den_local;
      if (need_grad_sum) {
        grad_blocks[blk] = grad_local;
      }
    }
    for (size_t blk = 0; blk < num_blocks; ++blk) {
      wireLengthGradSum_ += wl_blocks[blk];
      densityGradSum_ += den_blocks[blk];
      if (need_grad_sum) {
        gradSum += grad_blocks[blk];
      }
    }
  } else {
    for (size_t i = 0; i < numGCells; i++) {
      wireLengthGradSum_ += std::fabs(wireLengthGrads[i].x);
      wireLengthGradSum_ += std::fabs(wireLengthGrads[i].y);

      densityGradSum_ += std::fabs(densityGrads[i].x);
      densityGradSum_ += std::fabs(densityGrads[i].y);

      if (need_grad_sum) {
        gradSum += std::fabs(sumGrads[i].x) + std::fabs(sumGrads[i].y);
      }
    }
  }

  debugPrint(log_,
             GPL,
             "updateGrad",
             1,
             "WireLengthGradSum: {:g}",
             wireLengthGradSum_);
  debugPrint(
      log_, GPL, "updateGrad", 1, "DensityGradSum: {:g}", densityGradSum_);
  debugPrint(log_, GPL, "updateGrad", 1, "GradSum: {:g}", gradSum);
}

void NesterovBase::nbUpdatePrevGradient(float wlCoeffX, float wlCoeffY)
{
  updateGradients(prevSLPSumGrads_,
                  prevSLPWireLengthGrads_,
                  prevSLPDensityGrads_,
                  wlCoeffX,
                  wlCoeffY);
}

void NesterovBase::nbUpdateCurGradient(float wlCoeffX, float wlCoeffY)
{
  updateGradients(curSLPSumGrads_,
                  curSLPWireLengthGrads_,
                  curSLPDensityGrads_,
                  wlCoeffX,
                  wlCoeffY);
}

void NesterovBase::nbUpdateNextGradient(float wlCoeffX, float wlCoeffY)
{
  updateGradients(nextSLPSumGrads_,
                  nextSLPWireLengthGrads_,
                  nextSLPDensityGrads_,
                  wlCoeffX,
                  wlCoeffY);
}

void NesterovBase::updateInitialPrevSLPCoordi()
{
  assert(omp_get_thread_num() == 0);

#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    nb_device_ctx_->updateInitialPrevSLPCoordi(
        npVars_->initialPrevCoordiUpdateCoef);
    nb_device_ctx_->syncPrevSLPToHost(prevSLPCoordi_);
    commitCoordsToDeviceState(SlpSlot::Prev);
    return;
  }
#endif

#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (size_t i = 0; i < nb_gcells_.size(); i++) {
    SoaRef<GCell> curGCell = nb_gcells_[i];

    if (curGCell->isLocked()) {
      prevSLPCoordi_[i] = curSLPCoordi_[i];
      continue;
    }

    float prevCoordiX
        = curSLPCoordi_[i].x
          - (npVars_->initialPrevCoordiUpdateCoef * curSLPSumGrads_[i].x);

    float prevCoordiY
        = curSLPCoordi_[i].y
          - (npVars_->initialPrevCoordiUpdateCoef * curSLPSumGrads_[i].y);

    FloatPoint newCoordi(getDensityCoordiLayoutInsideX(curGCell, prevCoordiX),
                         getDensityCoordiLayoutInsideY(curGCell, prevCoordiY));

    prevSLPCoordi_[i] = newCoordi;
  }
}

void NesterovBase::updateDensityCenterCur()
{
  updateGCellDensityCenterLocation(curCoordi_);
}
void NesterovBase::updateDensityCenterCurSLP()
{
  updateGCellDensityCenterLocation(curSLPCoordi_);
}
void NesterovBase::updateDensityCenterPrevSLP()
{
  updateGCellDensityCenterLocation(prevSLPCoordi_);
}
void NesterovBase::updateDensityCenterNextSLP()
{
  updateGCellDensityCenterLocation(nextSLPCoordi_);
}

void NesterovBase::resetMinSumOverflow()
{
  // reset the divergence detect conditions
  minSumOverflow_ = 1e30;
  hpwlWithMinSumOverflow_ = 1e30;
}

float NesterovBase::getPhiCoef(float scaledDiffHpwl) const
{
  debugPrint(
      log_, GPL, "getPhiCoef", 1, "InputScaleDiffHPWL: {:g}", scaledDiffHpwl);

  float retCoef = (scaledDiffHpwl < 0)
                      ? nbVars_.maxPhiCoef
                      : nbVars_.maxPhiCoef
                            * pow(nbVars_.maxPhiCoef, scaledDiffHpwl * -1.0);
  retCoef = std::max(nbVars_.minPhiCoef, retCoef);
  return retCoef;
}

void NesterovBase::updateNextIter(const int iter)
{
  assert(omp_get_thread_num() == 0);
  if (isConverged_) {
    return;
  }

  // swap vector pointers
  std::swap(prevSLPCoordi_, curSLPCoordi_);
  std::swap(prevSLPWireLengthGrads_, curSLPWireLengthGrads_);
  std::swap(prevSLPDensityGrads_, curSLPDensityGrads_);
  std::swap(prevSLPSumGrads_, curSLPSumGrads_);

  // Prevent locked instances from moving
#pragma omp parallel for num_threads(nbc_->getNumThreads())
  for (size_t k = 0; k < nb_gcells_.size(); ++k) {
    if (nb_gcells_[k]->isInstance() && nb_gcells_[k]->isLocked()) {
      nextSLPCoordi_[k] = curSLPCoordi_[k];
      nextSLPWireLengthGrads_[k] = curSLPWireLengthGrads_[k];
      nextSLPDensityGrads_[k] = curSLPDensityGrads_[k];
      nextSLPSumGrads_[k] = curSLPSumGrads_[k];
      nextCoordi_[k] = curCoordi_[k];
    }
  }

  std::swap(curSLPCoordi_, nextSLPCoordi_);
  std::swap(curSLPWireLengthGrads_, nextSLPWireLengthGrads_);
  std::swap(curSLPDensityGrads_, nextSLPDensityGrads_);
  std::swap(curSLPSumGrads_, nextSLPSumGrads_);

  std::swap(curCoordi_, nextCoordi_);
  if (io_) {
    io_->commitNext(iter);
  }

#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    nb_device_ctx_->rotateForNextIter();
  }
#endif

  // In a macro dominated design like mock-array you may be placing
  // very few std cells in a sea of fixed macros.  The overflow denominator
  // may be quite small and prevent convergence.  This is mostly due
  // to our limited ability to move instances off macros cleanly.  As that
  // improves this should no longer be needed.
  const float fractionOfMaxIters
      = static_cast<float>(iter) / npVars_->maxNesterovIter;
  const float overflowDenominator
      = std::max(static_cast<float>(getNesterovInstsArea()),
                 fractionOfMaxIters * pb_->nonPlaceInstsArea() * 0.05f);

  sum_overflow_ = getOverflowArea() / overflowDenominator;
  sum_overflow_unscaled_ = getOverflowAreaUnscaled() / overflowDenominator;

  int64_t hpwl = nbc_->getHpwl();

  float hpwl_percent_change = 0.0;
  if (iter == 0 || (iter) % 10 == 0) {
    if (prev_reported_hpwl_ != 0) {
      hpwl_percent_change = (static_cast<double>(hpwl - prev_reported_hpwl_)
                             / static_cast<double>(prev_reported_hpwl_))
                            * 100.0;
    }
    prev_reported_hpwl_ = hpwl;
    prev_reported_overflow_unscaled_ = sum_overflow_unscaled_;

    std::string group_name;
    if (pb_->getGroup()) {
      group_name = fmt::format(" ({})", pb_->getGroup()->getName());
    }

    if ((iter == 0 || reprint_iter_header_) && !pb_->getGroup()) {
      if (iter == 0) {
        log_->info(GPL, 31, "HPWL: Half-Perimeter Wirelength");
      }

      const std::string nesterov_header
          = fmt::format("{:>9} | {:>8} | {:>13} | {:>8} | {:>9} | {:>5}",
                        "Iteration",
                        "Overflow",
                        "HPWL (um)",
                        "HPWL(%)",
                        "Penalty",
                        "Group");

      log_->report(nesterov_header);
      log_->report(
          "---------------------------------------------------------------");

      reprint_iter_header_ = false;
    }

    dbBlock* block = pb_->db()->getChip()->getBlock();
    log_->report("{:9d} | {:8.4f} | {:13.6e} | {:+7.2f}% | {:9.2e} | {:>5}",
                 iter,
                 sum_overflow_unscaled_,
                 block->dbuToMicrons(hpwl),
                 hpwl_percent_change,
                 densityPenalty_,
                 group_name);
  }

  float phiCoef = getPhiCoef(static_cast<float>(hpwl - prev_hpwl_)
                             / npVars_->referenceHpwl);
  phiCoef_ = phiCoef;
  debugPrint(log_, GPL, "updateNextIter", 1, "PreviousHPWL: {}", prev_hpwl_);
  debugPrint(log_, GPL, "updateNextIter", 1, "NewHPWL: {}", hpwl);
  debugPrint(log_, GPL, "updateNextIter", 1, "PhiCoef: {:g}", phiCoef);
  // curSLPSumGrads_ is host-stale on the device-resident path (grads live on
  // the GPU and are pulled back only at snapshot boundaries), so the norm
  // would read as 0 there — print it only when the host vector is live.
  if (!nb_device_ctx_) {
    debugPrint(log_,
               GPL,
               "updateNextIter",
               1,
               "Gradient: {:g}",
               getSecondNorm(curSLPSumGrads_));
  }
  debugPrint(log_, GPL, "updateNextIter", 1, "Phi: {:g}", getSumPhi());
  debugPrint(
      log_, GPL, "updateNextIter", 1, "Overflow: {:g}", sum_overflow_unscaled_);

  densityPenalty_ *= phiCoef;
  prev_hpwl_ = hpwl;

  peak_coordi_distance_ = std::max(peak_coordi_distance_, coordiDistance_);

  if (iter > 50 && minSumOverflow_ > sum_overflow_unscaled_) {
    minSumOverflow_ = sum_overflow_unscaled_;
    hpwlWithMinSumOverflow_ = prev_hpwl_;
  }
}

bool NesterovBase::nesterovUpdateStepLength()
{
  if (isConverged_) {
    return true;
  }

  float newStepLength = getStepLength(
      curSLPCoordi_, curSLPSumGrads_, nextSLPCoordi_, nextSLPSumGrads_);

  debugPrint(log_, GPL, "np", 1, "NewStepLength: {:g}", newStepLength);

  if (std::isnan(newStepLength) || std::isinf(newStepLength)) {
    isDiverged_ = true;
    return false;
  }

  if (newStepLength > stepLength_ * 0.95) {
    stepLength_ = newStepLength;
    return false;
  }
  if (newStepLength < 0.01) {
    stepLength_ = 0.01;
    return false;
  }

  stepLength_ = newStepLength;

  return true;
}

void NesterovBase::updateNextCoordinatesColumns(float coeff)
{
  // fill in nextCoordinates with given stepLength_
  // Independent writes to nextCoordi_[k] / nextSLPCoordi_[k] — trivially
  // parallel, bit-identical to the serial version.
  const auto& cx = curCoordi_.x();
  const auto& cy = curCoordi_.y();
  const auto& sx = curSLPCoordi_.x();
  const auto& sy = curSLPCoordi_.y();
  const auto& gx = curSLPSumGrads_.x();
  const auto& gy = curSLPSumGrads_.y();
  auto& nx = nextCoordi_.x();
  auto& ny = nextCoordi_.y();
  auto& nsx = nextSLPCoordi_.x();
  auto& nsy = nextSLPCoordi_.y();
  const auto inside = [](float value, float half_size, int lower, int upper) {
    float adjusted = value;
    if (value - half_size < lower) {
      adjusted = lower + half_size;
    }
    if (value + half_size > upper) {
      adjusted = upper - half_size;
    }
    return adjusted;
  };
  for (const auto& cells : kernelRows()) {
    const auto& c = *cells.columns;
    const auto& lx = c.column<GCellColumns::dLx>();
    const auto& ly = c.column<GCellColumns::dLy>();
    const auto& ux = c.column<GCellColumns::dUx>();
    const auto& uy = c.column<GCellColumns::dUy>();
    const auto& locked = c.column<GCellColumns::locked>();
#pragma omp parallel for num_threads(nbc_->getNumThreads())
    for (size_t j = 0; j < cells.rows.size(); ++j) {
      const size_t r = cells.rows[j], k = cells.indices[j];
      if (locked[r]) {
        nx[k] = cx[k];
        ny[k] = cy[k];
        nsx[k] = sx[k];
        nsy[k] = sy[k];
        continue;
      }
      const float x = sx[k] + stepLength_ * gx[k];
      const float y = sy[k] + stepLength_ * gy[k];
      const float slp_x = x + coeff * (x - cx[k]);
      const float slp_y = y + coeff * (y - cy[k]);
      const float hx = (ux[r] - lx[r]) / 2.0f;
      const float hy = (uy[r] - ly[r]) / 2.0f;
      nx[k] = inside(x, hx, bg_.lx(), bg_.ux());
      ny[k] = inside(y, hy, bg_.ly(), bg_.uy());
      nsx[k] = inside(slp_x, hx, bg_.lx(), bg_.ux());
      nsy[k] = inside(slp_y, hy, bg_.ly(), bg_.uy());
    }
  }
}

void NesterovBase::nesterovUpdateCoordinates(float coeff)
{
  if (isConverged_) {
    return;
  }

#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    nb_device_ctx_->nesterovCoordUpdate(stepLength_, coeff);
    if (use_device_density_) {
      // Device-resident density pipeline: scatter + Poisson stay on device;
      // only the overflow scalars (and optionally sumPhi) come back. Host
      // coords/bins go stale — cold paths refresh via pullCoordsFromDevice.
      const bool want_sum_phi = log_->debugCheck(GPL, "updateNextIter", 1);
      const NesterovDeviceContext::DensityIterResult r
          = nb_device_ctx_->densitySolveIteration(
              region_density_field_.get(), SlpSlot::Next, want_sum_phi);
      bg_.setOverflowAreas(static_cast<int64_t>(r.overflow_area),
                           static_cast<int64_t>(r.overflow_area_unscaled));
      sumPhi_ = r.sum_phi;
      commitCoordsToDeviceState(SlpSlot::Next);
      host_coords_fresh_ = false;
      return;
    }
    nb_device_ctx_->syncCoordsToHost(nextSLPCoordi_, nextCoordi_);
    updateGCellDensityCenterLocation(nextSLPCoordi_);
    updateDensityFieldBin();
    commitCoordsToDeviceState(SlpSlot::Next);
    return;
  }
#endif

  updateNextCoordinatesColumns(coeff);

  if (io_) {
    io_->computeNext();
  }

  // Update Density
  updateGCellDensityCenterLocation(nextSLPCoordi_);
  updateDensityFieldBin();
}

void NesterovBase::nesterovAdjustPhi()
{
  if (isConverged_) {
    return;
  }

  // dynamic adjustment for
  // better convergence with
  // large designs
  if (!nbVars_.isMaxPhiCoefChanged && sum_overflow_unscaled_ < 0.35f) {
    nbVars_.isMaxPhiCoefChanged = true;
    nbVars_.maxPhiCoef *= 0.99;
  }
  // keep maxPhiCoef > 1.0, avoid decreasing densityPenalty
  if (nbVars_.maxPhiCoef <= 1.0f) {
    nbVars_.maxPhiCoef = 1.01f;
  }
}

void NesterovBase::saveSnapshot()
{
  if (isConverged_) {
    return;
  }

  // Pull from device so the subsequent revertToSnapshot pushes back real
  // values, not zeros.
  pullSlpFromDevice();

  // save snapshots for routability-driven
  snapshotCoordi_ = curCoordi_;
  snapshotSLPCoordi_ = curSLPCoordi_;
  snapshotSLPSumGrads_ = curSLPSumGrads_;
  snapshotPrevSLPSumGrads_ = prevSLPSumGrads_;
  snapshotDensityPenalty_ = densityPenalty_;
  snapshotStepLength_ = stepLength_;
  if (io_) {
    io_->saveSnapshot();
  }
}

bool NesterovBase::checkConvergence(int gpl_iter_count,
                                    int routability_gpl_iter_count,
                                    RouteBase* rb)
{
  assert(omp_get_thread_num() == 0);
  if (isConverged_) {
    return true;
  }
  if (sum_overflow_unscaled_ <= npVars_->targetOverflow) {
    const bool has_group = pb_->getGroup();
    const std::string group_name = has_group ? pb_->getGroup()->getName() : "";
    const int final_iter = gpl_iter_count;
    dbBlock* block = pb_->db()->getChip()->getBlock();

    log_->report("{:9d} | {:8.4f} | {:13.6e} | {:>8} | {:9.2e} | {:>5}",
                 final_iter,
                 sum_overflow_unscaled_,
                 block->dbuToMicrons(nbc_->getHpwl()),
                 "",  // No % delta
                 densityPenalty_,
                 group_name);
    log_->report(
        "---------------------------------------------------------------");

    if (has_group) {
      log_->info(GPL,
                 1016,
                 "Region '{}' placement finished at iteration {}",
                 group_name,
                 final_iter);
    } else {
      log_->info(
          GPL, 1001, "Global placement finished at iteration {}", final_iter);
      log_->metric("gpl__convergence__iteration", final_iter);
      if (npVars_->routability_driven_mode) {
        log_->info(GPL,
                   1017,
                   "Routability mode iteration count: {}",
                   routability_gpl_iter_count);
        log_->metric("gpl__routability__iteration", routability_gpl_iter_count);
      }
    }

    if (npVars_->routability_driven_mode) {
      updateDbIoPins();
      rb->calculateRudyTiles();
      rb->updateRudyAverage(false);
      log_->info(GPL,
                 1005,
                 "Routability final weighted congestion: {:.4f}",
                 rb->getRudyAverage());
      log_->metric("gpl__routability__congestion", rb->getRudyAverage());
    }

    log_->info(GPL,
               1002,
               "Placed Cell Area            {:10.4f}",
               block->dbuAreaToMicrons(getNesterovInstsArea()));

    log_->info(GPL,
               1003,
               "Available Free Area         {:10.4f}",
               block->dbuAreaToMicrons(whiteSpaceArea_));

    log_->info(GPL,
               1004,
               "Minimum Feasible Density        {:.4f} (cell_area / free_area)",
               uniformTargetDensity_);

    // The target density should not fall below the uniform density,
    // which is the lower bound: instance_area / whitespace_area.
    // Values below this lead to negative filler area (physically invalid).
    //
    // While the theoretical upper bound is 1.0 (fully using all whitespace),
    // a practical way to define the target density may be based on desired
    // whitespace usage: instance_area / (whitespace_area * usage).
    log_->info(GPL, 1006, "  Suggested Target Densities:");
    log_->info(
        GPL,
        1007,
        "    - For 90% usage of free space: {:.4f}",
        static_cast<double>(getNesterovInstsArea()) / (whiteSpaceArea_ * 0.90));

    log_->info(
        GPL,
        1008,
        "    - For 80% usage of free space: {:.4f}",
        static_cast<double>(getNesterovInstsArea()) / (whiteSpaceArea_ * 0.80));

    if (static_cast<double>(getNesterovInstsArea()) / (whiteSpaceArea_ * 0.50)
        <= 1.0) {
      log_->info(GPL,
                 1009,
                 "    - For 50% usage of free space: {:.4f}",
                 static_cast<double>(getNesterovInstsArea())
                     / (whiteSpaceArea_ * 0.50));
    }

    if (uniformTargetDensity_ > 0.95f) {
      log_->warn(GPL,
                 1015,
                 "High uniform density (>{:.2f}) may cause congestion or "
                 "legalization issues.",
                 uniformTargetDensity_);
    }

#pragma omp parallel for num_threads(nbc_->getNumThreads())
    for (auto gCell : nb_gcells_) {
      if (!gCell->isInstance()) {
        continue;
      }
      gCell->lock();
    }

    isConverged_ = true;
    return true;
  }

  return false;
}

// Displacement is not monotone over a run: it is small while the penalty is
// still weak, peaks as the cells spread, and falls again as the placement
// settles. So "settled" cannot mean "small" - it has to mean "down from the
// peak". The quiet opening stretch also reads as settled by that test, which
// is harmless because every caller conjoins this with an overflow gate that
// the opening stretch cannot pass.
bool NesterovBase::isSettled() const
{
  if (peak_coordi_distance_ <= 0) {
    return false;
  }
  return coordiDistance_ <= kSettleFraction * peak_coordi_distance_;
}

float NesterovBase::getSettleRatio() const
{
  if (peak_coordi_distance_ <= 0) {
    return 1.0f;
  }
  return coordiDistance_ / peak_coordi_distance_;
}

bool NesterovBase::checkDivergence()
{
  if (sum_overflow_unscaled_ < 0.2f
      && sum_overflow_unscaled_ - minSumOverflow_ >= 0.02f
      && hpwlWithMinSumOverflow_ * 1.2f < prev_hpwl_) {
    isDiverged_ = true;
    log_->warn(GPL, 323, "Divergence detected between consecutive iterations");
  }

  // Check if both overflow and HPWL increase.
  //
  // This holds at any overflow. It used to be gated on the descent having
  // reached 0.2, which was standing in for "not across a routability revert" -
  // a revert resets minSumOverflow_, so the gate stayed shut until overflow
  // came back down. revertToSnapshot() now clears the reported baseline
  // itself, so the gate is no longer load bearing, and a design whose overflow
  // stalls above 0.2 is no longer left with divergence detection switched off
  // for the rest of the run.
  if (prev_reported_overflow_unscaled_ > 0 && prev_reported_hpwl_ > 0) {
    float overflow_change
        = sum_overflow_unscaled_ - prev_reported_overflow_unscaled_;
    float hpwl_increase = (static_cast<float>(prev_hpwl_ - prev_reported_hpwl_))
                          / static_cast<float>(prev_reported_hpwl_);

    const float overflow_acceptance = 0.05f;
    const float hpwl_acceptance = 0.25f;
    if (overflow_change >= overflow_acceptance
        && hpwl_increase >= hpwl_acceptance) {
      isDiverged_ = true;
      log_->warn(GPL,
                 324,
                 "Divergence detected between reported values. Overflow "
                 "change: {:g}, HPWL increase: {:g}%.",
                 overflow_change,
                 hpwl_increase * 100.0f);
    }
  }

  return isDiverged_;
}

bool NesterovBase::revertToSnapshot()
{
  if (isConverged_) {
    return true;
  }
  // CPU semantics keep the pre-revert prevSLP coords (they are NOT part of
  // the snapshot) and push them back to device below. With the
  // device-resident pipeline the host copies are stale — refresh first.
  pullCoordsFromDevice();
  // revert back the current density penality
  curCoordi_ = snapshotCoordi_;
  curSLPCoordi_ = snapshotSLPCoordi_;
  curSLPSumGrads_ = snapshotSLPSumGrads_;
  prevSLPSumGrads_ = snapshotPrevSLPSumGrads_;
  densityPenalty_ = snapshotDensityPenalty_;
  stepLength_ = snapshotStepLength_;
  if (io_) {
    io_->revertToSnapshot();
  }

  updateGCellDensityCenterLocation(curCoordi_);
  updateDensityFieldBin();

#ifdef ENABLE_GPU
  if (nb_device_ctx_) {
    nb_device_ctx_->syncCoordsToDevice(curSLPCoordi_,
                                       prevSLPCoordi_,
                                       curCoordi_,
                                       curSLPSumGrads_,
                                       prevSLPSumGrads_);
    commitCoordsToDeviceState(SlpSlot::Cur);
    host_coords_fresh_ = true;
  }
#endif

  isDiverged_ = false;

  // A revert moves overflow and HPWL discontinuously, so the reported values
  // carried over from before it describe a placement that no longer exists.
  // Divergence is a claim about a trend, and there is no trend across a jump:
  // clear the baseline so the next comparison starts from where the revert
  // landed.
  prev_reported_hpwl_ = 0;
  prev_reported_overflow_unscaled_ = 0;

  return true;
}

void NesterovBaseCommon::moveGCell(odb::dbInst* db_inst)
{
  pin_gradients_valid_ = false;
  auto it = db_inst_to_nbc_index_map_.find(db_inst);
  if (it == db_inst_to_nbc_index_map_.end()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "warning: db_inst {} not found in db_inst_to_nbc_index_map_",
               db_inst->getName());
    return;
  }

  SoaRef<GCell> gcell = getGCellByIndex(it->second);
  odb::dbBox* bbox = db_inst->getBBox();
  gcell->setAllLocations(
      bbox->xMin(), bbox->yMin(), bbox->xMax(), bbox->yMax());
#ifdef ENABLE_GPU
  if (device_state_) {
    device_state_->invalidateCoords();
  }
#endif
}

void NesterovBaseCommon::resizeGCell(odb::dbInst* db_inst)
{
  pin_gradients_valid_ = false;
  auto it = db_inst_to_nbc_index_map_.find(db_inst);
  if (it == db_inst_to_nbc_index_map_.end()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "warning: db_inst {} not found in db_inst_to_nbc_index_map_",
               db_inst->getName());
    return;
  }

  SoaRef<GCell> gcell = getGCellByIndex(it->second);
  if (!gcell->contains(db_inst)) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "warning: gcell {} found in db_inst_map_ as {}",
               gcell->getName(),
               db_inst->getName());
  }

  int64_t prevCellArea
      = static_cast<int64_t>(gcell->dx()) * static_cast<int64_t>(gcell->dy());

  // pull new instance dimensions from DB
  for (SoaRef<Instance> inst : gcell->insts()) {
    inst->copyDbLocation(pbc_.get());
  }
  // update gcell
  gcell->updateLocations();
  gcell->setAreaChangeType(GCell::GCellChange::kTimingDriven);
#ifdef ENABLE_GPU
  if (device_state_) {
    device_state_->invalidateCoords();
  }
#endif

  int64_t newCellArea
      = static_cast<int64_t>(gcell->dx()) * static_cast<int64_t>(gcell->dy());
  int64_t area_change = newCellArea - prevCellArea;
  delta_area_ += area_change;
  if (area_change > 0) {
    gcell->setAreaChangeType(GCell::GCellChange::kUpsize);
  } else if (area_change < 0) {
    gcell->setAreaChangeType(GCell::GCellChange::kDownsize);
  } else {
    gcell->setAreaChangeType(GCell::GCellChange::kResizeNoChange);
  }
}

std::optional<NesterovBase::SlpState> NesterovBase::getSlpState(
    odb::dbInst* db_inst)
{
  const auto it = db_inst_to_nb_index_.find(db_inst);
  if (it == db_inst_to_nb_index_.end()) {
    return std::nullopt;
  }
  pullSlpFromDevice();
  const size_t k = it->second;
  return SlpState{prevSLPCoordi_[k],
                  prevSLPSumGrads_[k],
                  curSLPCoordi_[k],
                  curSLPSumGrads_[k]};
}

void NesterovBase::updateGCellState()
{
  for (auto& db_inst : new_instances_) {
    auto db_it = db_inst_to_nb_index_.find(db_inst);
    if (db_it != db_inst_to_nb_index_.end()) {
      size_t gcells_index = db_it->second;
      GCellHandle& handle = nb_gcells_[gcells_index];
      SoaRef<GCell> gcell = handle;

      for (auto gpin : gcell->gPins()) {
        gpin->getPbPin()->updateCoordi(gpin->getPbPin()->getDbITerm());
        gpin->updateCoordi();
      }

      // analogous to NesterovBase::updateDensitySize()
      float scaleX = 0, scaleY = 0;
      float densitySizeX = 0, densitySizeY = 0;
      if (gcell->dx() < REPLACE_SQRT2 * bg_.getBinSizeX()) {
        scaleX = static_cast<float>(gcell->dx())
                 / static_cast<float>(REPLACE_SQRT2 * bg_.getBinSizeX());
        densitySizeX = REPLACE_SQRT2 * static_cast<float>(bg_.getBinSizeX());
      } else {
        scaleX = 1.0;
        densitySizeX = gcell->dx();
      }

      if (gcell->dy() < REPLACE_SQRT2 * bg_.getBinSizeY()) {
        scaleY = static_cast<float>(gcell->dy())
                 / static_cast<float>(REPLACE_SQRT2 * bg_.getBinSizeY());
        densitySizeY = REPLACE_SQRT2 * static_cast<float>(bg_.getBinSizeY());
      } else {
        scaleY = 1.0;
        densitySizeY = gcell->dy();
      }

      gcell->setDensitySize(densitySizeX, densitySizeY);
      gcell->setDensityScale(scaleX * scaleY);

      // analogous to NesterovBase::initDensity1()
      updateDensityCoordiLayoutInside(gcell);
      curSLPCoordi_[gcells_index] = prevSLPCoordi_[gcells_index]
          = curCoordi_[gcells_index] = initCoordi_[gcells_index]
          = FloatPoint(gcell->dCx(), gcell->dCy());

      // Gradients are left to NesterovPlace::refreshCurGradients(), which
      // evaluates every GCell once the whole repair has landed. The prev slot
      // needs no seeding: only init() reads it, and updateNextIter() rotates
      // it out before the next read.
    } else {
      // Not finding a db_inst in the map should not be a problem. Just ignore
      // Occurs when instance created and destroyed in same iteration.
      // destroyCbkGCell() now drops such entries, so this is not expected.
      debugPrint(log_,
                 GPL,
                 "callbacks",
                 1,
                 "warning: updateGCellState, db_inst not found in "
                 "db_inst_to_nb_index_");
    }
  }
  new_instances_.clear();
}

void NesterovBase::createCbkGCell(odb::dbInst* db_inst, size_t stor_index)
{
  debugPrint(log_,
             GPL,
             "callbacks",
             2,
             "NesterovBase {}: createGCell {}",
             pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level",
             db_inst->getName());
  auto gcell = nbc_->getGCellByIndex(stor_index);
  if (gcell != nullptr) {
    new_instances_.insert(db_inst);
    appendCellHandle({nbc_.get(), stor_index});
    size_t gcells_index = nb_gcells_.size() - 1;
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "NesterovBase {}: createGCell {}, index: {}",
               pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level",
               db_inst->getName(),
               gcells_index);
    db_inst_to_nb_index_[db_inst] = gcells_index;
    appendParallelVectors();
  } else {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "Error. Trying to create gCell but it is nullptr!");
  }
}

size_t NesterovBaseCommon::createCbkGCell(odb::dbInst* db_inst)
{
  pin_gradients_valid_ = false;
  debugPrint(
      log_, GPL, "callbacks", 2, "NBC createCbkGCell {}", db_inst->getName());
  Instance pb_inst(db_inst, pbc_.get(), log_, pbc_->instanceColumns());

  pb_insts_stor_.push_back(std::move(pb_inst));
  GCell gcell(pb_insts_stor_.back().ref(), cell_columns_);
  min_rc_width_.push_back(gcell.dx());
  min_rc_height_.push_back(gcell.dy());
  gCellStor_.push_back(std::move(gcell));
  SoaRef<GCell> gcell_ptr = gCellStor_.back().ref();
  gCellMap_.resize(
      pbc_->instanceColumns()->column<InstanceColumns::lx>().size(),
      std::numeric_limits<uint32_t>::max());
  gCellMap_[gcell_ptr->insts()[0].row()] = gcell_ptr.row();
  db_inst_to_nbc_index_map_[db_inst] = gCellStor_.size() - 1;

  int64_t area_change = static_cast<int64_t>(gcell_ptr->dx())
                        * static_cast<int64_t>(gcell_ptr->dy());
  delta_area_ += area_change;
  new_gcells_count_++;
  gcell_ptr->setAreaChangeType(GCell::GCellChange::kNewInstance);
  return gCellStor_.size() - 1;
}

void NesterovBaseCommon::createCbkGNet(odb::dbNet* db_net, bool skip_io_mode)
{
  pin_gradients_valid_ = false;
  debugPrint(log_, GPL, "callbacks", 3, "NBC createGNet");
  Net gpl_net(db_net, skip_io_mode, pbc_->netColumns());
  pb_nets_stor_.push_back(std::move(gpl_net));
  GNet gnet(pb_nets_stor_.back().ref(), net_columns_);
  gNetStor_.push_back(std::move(gnet));
  SoaRef<GNet> gnet_ptr = gNetStor_.back().ref();
  gNetMap_.resize(pbc_->netColumns()->column<NetColumns::lx>().size(),
                  std::numeric_limits<uint32_t>::max());
  gNetMap_[gnet_ptr->getPbNet().row()] = gnet_ptr.row();
  db_net_to_index_map_[db_net] = gNetStor_.size() - 1;
}

void NesterovBaseCommon::createCbkITerm(odb::dbITerm* iTerm)
{
  pin_gradients_valid_ = false;
  debugPrint(log_, GPL, "callbacks", 3, "NBC createITerm");
  Pin gpl_pin(iTerm, pbc_->pinColumns());
  pb_pins_stor_.push_back(std::move(gpl_pin));
  GPin gpin(pb_pins_stor_.back().ref(), pin_columns_);
  gPinStor_.push_back(std::move(gpin));
  SoaRef<GPin> gpin_ptr = gPinStor_.back().ref();
  gPinMap_.resize(pbc_->pinColumns()->column<PinColumns::cx>().size(),
                  std::numeric_limits<uint32_t>::max());
  gPinMap_[gpin_ptr->getPbPin().row()] = gpin_ptr.row();
  db_iterm_to_index_map_[iTerm] = gPinStor_.size() - 1;
}

// assuming fixpointers will be called later
//  maintaining consistency in NBC::gcellStor_ and NB::gCells_
std::optional<std::pair<odb::dbInst*, size_t>> NesterovBase::destroyCbkGCell(
    odb::dbInst* db_inst)
{
  debugPrint(log_,
             GPL,
             "callbacks",
             2,
             "NesterovBase {}: destroyCbkGCell {}",
             pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level",
             db_inst->getName());
  // An instance created and destroyed before updateGCellState() runs must not
  // be seeded later through a stale pointer.
  new_instances_.erase(db_inst);

  auto db_it = db_inst_to_nb_index_.find(db_inst);
  if (db_it == db_inst_to_nb_index_.end()) {
    // not found
    return std::nullopt;
  }

  const size_t last_index = nb_gcells_.size() - 1;
  const size_t gcell_index = db_it->second;
  debugPrint(
      log_,
      GPL,
      "callbacks",
      2,
      "NesterovBase {}: destroyCbkGCell {}, last_index {}, gcell_index {}",
      pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level",
      db_inst->getName(),
      last_index,
      gcell_index);

  GCellHandle& handle = nb_gcells_[gcell_index];

  if (handle->isFiller()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "error: trying to destroy filler gcell during callback!");
    return std::nullopt;
  }

  swapAndPopParallelVectors(gcell_index, last_index);
  eraseCellHandle(gcell_index);
  db_inst_to_nb_index_.erase(db_it);

  // From now on gcell_index is the index for the replacement (previous last
  // element)
  size_t replacer_index = gcell_index;
  if (replacer_index != last_index) {
    rebindHandleIndex(replacer_index);
  }

  return nbc_->destroyCbkGCell(db_inst);
}

bool NesterovBase::updateHandle(odb::dbInst* db_inst, size_t handle)
{
  auto it = db_inst_to_nb_index_.find(db_inst);
  if (it == db_inst_to_nb_index_.end()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "NesterovBase {} updateHandle: dbInst {} not found in NB map!",
               pb_->getGroup() ? pb_->getGroup()->getName() : "Top-level",
               db_inst->getName());
    return false;
  }
  rebindCellHandle(it->second, {nbc_.get(), handle});
  return true;
}

std::optional<std::pair<odb::dbInst*, size_t>>
NesterovBaseCommon::destroyCbkGCell(odb::dbInst* db_inst)
{
  pin_gradients_valid_ = false;
  auto it = db_inst_to_nbc_index_map_.find(db_inst);
  if (it == db_inst_to_nbc_index_map_.end()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "warn db_inst ({}) not found in db_inst_to_NBC_index_map_ when "
               "trying to "
               "destroy GCell on NBC",
               db_inst->getName());
    return std::nullopt;
  }

  size_t index_remove = it->second;
  db_inst_to_nbc_index_map_.erase(it);

  size_t last_index = gCellStor_.size() - 1;

  std::optional<std::pair<odb::dbInst*, size_t>> replacement = std::nullopt;
  if (index_remove != last_index) {
    gCellStor_.swapRows(index_remove, last_index);
    std::swap(min_rc_width_[index_remove], min_rc_width_[last_index]);
    std::swap(min_rc_height_[index_remove], min_rc_height_[last_index]);

    odb::dbInst* swapped_inst = gCellStor_[index_remove].insts()[0]->dbInst();
    db_inst_to_nbc_index_map_[swapped_inst] = index_remove;
    replacement = {swapped_inst, index_remove};
  } else {
    replacement = {nullptr, index_remove};
  }

  int64_t area_change = static_cast<int64_t>(gCellStor_.back().dx())
                        * static_cast<int64_t>(gCellStor_.back().dy());
  delta_area_ -= area_change;
  deleted_gcells_count_++;

  gCellStor_.pop_back();
  min_rc_width_.pop_back();
  min_rc_height_.pop_back();
  return replacement;
}

void NesterovBase::cutFillerCells(int64_t inflation_area)
{
  // Snapshots per-filler host vector state below — must be fresh.
  pullCoordsFromDevice();
  dbBlock* block = pb_->db()->getChip()->getBlock();
  if (inflation_area < 0) {
    log_->warn(GPL,
               313,
               "Negative area provided to remove fillers: {}. Expected "
               "positive value, ignoring.",
               block->dbuAreaToMicrons(inflation_area));
    return;
  }


  int removed_count = 0;
  const int64_t single_filler_area = getFillerCellArea();
  const int64_t max_fllers_to_remove
      = std::min(inflation_area / single_filler_area,
                 static_cast<int64_t>(fillerStor_.size()));

  removed_fillers_.reserve(removed_fillers_.size()
                           + static_cast<size_t>(max_fllers_to_remove));
  int64_t filler_area_before_removal = totalFillerArea_;
  size_t num_filler_before_removal = fillerStor_.size();
  int64_t availableFillerArea = single_filler_area * fillerStor_.size();
  int64_t originalInflationArea = inflation_area;

  for (int i = nb_gcells_.size() - 1;
       i >= 0 && removed_count < max_fllers_to_remove;
       --i) {
    if (nb_gcells_[i]->isFiller()) {
      const GCell removed = fillerStor_[nb_gcells_[i].getStorageIndex()];
      removed_fillers_.gcells.push_back(removed);
      removed_fillers_.curSLPCoordi.emplace_back(curSLPCoordi_[i]);
      removed_fillers_.curSLPWireLengthGrads.emplace_back(
          curSLPWireLengthGrads_[i]);
      removed_fillers_.curSLPDensityGrads.emplace_back(curSLPDensityGrads_[i]);
      removed_fillers_.curSLPSumGrads.emplace_back(curSLPSumGrads_[i]);
      removed_fillers_.nextSLPCoordi.emplace_back(nextSLPCoordi_[i]);
      removed_fillers_.nextSLPWireLengthGrads.emplace_back(
          nextSLPWireLengthGrads_[i]);
      removed_fillers_.nextSLPDensityGrads.emplace_back(
          nextSLPDensityGrads_[i]);
      removed_fillers_.nextSLPSumGrads.emplace_back(nextSLPSumGrads_[i]);
      removed_fillers_.prevSLPCoordi.emplace_back(prevSLPCoordi_[i]);
      removed_fillers_.prevSLPWireLengthGrads.emplace_back(
          prevSLPWireLengthGrads_[i]);
      removed_fillers_.prevSLPDensityGrads.emplace_back(
          prevSLPDensityGrads_[i]);
      removed_fillers_.prevSLPSumGrads.emplace_back(prevSLPSumGrads_[i]);
      removed_fillers_.curCoordi.emplace_back(curCoordi_[i]);
      removed_fillers_.nextCoordi.emplace_back(nextCoordi_[i]);
      removed_fillers_.initCoordi.emplace_back(initCoordi_[i]);
      removed_fillers_.snapshotCoordi.emplace_back(snapshotCoordi_[i]);
      removed_fillers_.snapshotSLPCoordi.emplace_back(snapshotSLPCoordi_[i]);
      removed_fillers_.snapshotSLPSumGrads.emplace_back(
          snapshotSLPSumGrads_[i]);
      removed_fillers_.snapshotPrevSLPSumGrads.emplace_back(
          snapshotPrevSLPSumGrads_[i]);

      destroyFillerGCell(i);
      availableFillerArea -= single_filler_area;
      inflation_area -= single_filler_area;
      ++removed_count;
    }
  }

  totalFillerArea_ = availableFillerArea;

  if (single_filler_area * fillerStor_.size() != totalFillerArea_) {
    log_->warn(GPL,
               312,
               "Unexpected filler area! The value {}, should be equal to "
               "totalFillerArea_ {}.",
               block->dbuAreaToMicrons(single_filler_area * fillerStor_.size()),
               block->dbuAreaToMicrons(totalFillerArea_));
  }

  debugPrint(log_,
             GPL,
             "routability",
             1,
             "Removing fillers, count: Before: {}, After: {} ({:+.2f}%)",
             num_filler_before_removal,
             fillerStor_.size(),
             (num_filler_before_removal != 0)
                 ? (static_cast<double>(
                        static_cast<int64_t>(fillerStor_.size())
                        - static_cast<int64_t>(num_filler_before_removal))
                    / num_filler_before_removal * 100.0)
                 : 0.0);

  debugPrint(
      log_,
      GPL,
      "routability",
      1,
      "Filler area (um^2)     : Before: {:.3f}, After: {:.3f} ({:+.2f}%)",
      block->dbuAreaToMicrons(filler_area_before_removal),
      block->dbuAreaToMicrons(totalFillerArea_),
      (filler_area_before_removal != 0)
          ? (static_cast<double>(totalFillerArea_ - filler_area_before_removal)
             / filler_area_before_removal * 100.0)
          : 0.0);

  int64_t removedFillerArea = single_filler_area * removed_count;
  int64_t remainingInflationArea = originalInflationArea - removedFillerArea;

  debugPrint(log_,
             GPL,
             "routability",
             1,
             "Removed fillers count: {}, area removed: {:.3f} um^2. Remaining "
             "area to be "
             "compensated by modifying density: {:.3f} um^2",
             removed_count,
             block->dbuAreaToMicrons(removedFillerArea),
             block->dbuAreaToMicrons(remainingInflationArea));

  if (remainingInflationArea > single_filler_area) {
    int64_t totalGCellArea = getNesterovInstsArea() + removedFillerArea
                             + totalFillerArea_ + remainingInflationArea;
    setTargetDensity(static_cast<float>(totalGCellArea)
                     / static_cast<float>(getWhiteSpaceArea()));
    movableArea_ = whiteSpaceArea_ * targetDensity_;
    debugPrint(
        log_, GPL, "routability", 1, "New target density: {}", targetDensity_);
  }

  // nb_gcells_ has shrunk; rebuild the GPU device context against the new
  // size so subsequent Nesterov iterations keep running on the GPU instead
  // of silently falling through the nb_device_ctx_ guards on the CPU path.
  rebuildNbDeviceCtx();
}

void NesterovBase::destroyFillerGCell(size_t nb_index_remove)
{
  debugPrint(log_,
             GPL,
             "callbacks",
             2,
             "destroy filler nb index: {}, nb_gcells_ size: {}",
             nb_index_remove,
             nb_gcells_.size());
  size_t stor_last_index = fillerStor_.size() - 1;
  GCellHandle& gcell_remove = nb_gcells_[nb_index_remove];
  size_t stor_index_remove = gcell_remove.getStorageIndex();
  if (!gcell_remove->isFiller()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "trying to destroy filler, but gcell ({}) is not filler!",
               gcell_remove->getName());
    return;
  }
  if (stor_index_remove > stor_last_index) {
    debugPrint(
        log_,
        GPL,
        "callbacks",
        1,
        "destroy filler: index {} out of bounds for fillerStor_ (max:{})",
        stor_index_remove,
        stor_last_index);
    return;
  }

  size_t nb_last_index = nb_gcells_.size() - 1;
  swapAndPopParallelVectors(nb_index_remove, nb_last_index);
  eraseCellHandle(nb_index_remove);
  filler_stor_index_to_nb_index_.erase(stor_index_remove);
  if (nb_index_remove != nb_last_index) {
    rebindHandleIndex(nb_index_remove);
  }

  if (stor_index_remove != stor_last_index) {
    size_t replacer_index
        = filler_stor_index_to_nb_index_.find(stor_last_index)->second;
    fillerStor_.swapRows(stor_index_remove, stor_last_index);
    rebindCellHandle(replacer_index, {this, stor_index_remove});
    filler_stor_index_to_nb_index_[stor_index_remove] = replacer_index;
  }
  fillerStor_.pop_back();
}

void NesterovBase::restoreRemovedFillers()
{
  pullCoordsFromDevice();
  debugPrint(log_,
             GPL,
             "routability",
             1,
             "Restoring {} previously removed fillers.",
             removed_fillers_.size());

  if (removed_fillers_.empty()) {
    return;
  }

  size_t num_fill_before = fillerStor_.size();
  fillerStor_.reserve(num_fill_before + removed_fillers_.size());
  int64_t area_before = totalFillerArea_;

  for (size_t saved = 0; saved < removed_fillers_.size(); ++saved) {
    fillerStor_.push_back(removed_fillers_.gcells[saved]);
    size_t new_index = fillerStor_.size() - 1;
    appendCellHandle({this, new_index});
    filler_stor_index_to_nb_index_[new_index] = nb_gcells_.size() - 1;

    appendParallelVectors();
    size_t idx = nb_gcells_.size() - 1;
    debugPrint(log_, GPL, "callbacks", 2, "restore filler nb index:  {}", idx);
    // Restore parallel vector data
    curSLPCoordi_[idx] = removed_fillers_.curSLPCoordi[saved];
    curSLPWireLengthGrads_[idx] = removed_fillers_.curSLPWireLengthGrads[saved];
    curSLPDensityGrads_[idx] = removed_fillers_.curSLPDensityGrads[saved];
    curSLPSumGrads_[idx] = removed_fillers_.curSLPSumGrads[saved];

    nextSLPCoordi_[idx] = removed_fillers_.nextSLPCoordi[saved];
    nextSLPWireLengthGrads_[idx]
        = removed_fillers_.nextSLPWireLengthGrads[saved];
    nextSLPDensityGrads_[idx] = removed_fillers_.nextSLPDensityGrads[saved];
    nextSLPSumGrads_[idx] = removed_fillers_.nextSLPSumGrads[saved];

    prevSLPCoordi_[idx] = removed_fillers_.prevSLPCoordi[saved];
    prevSLPWireLengthGrads_[idx]
        = removed_fillers_.prevSLPWireLengthGrads[saved];
    prevSLPDensityGrads_[idx] = removed_fillers_.prevSLPDensityGrads[saved];
    prevSLPSumGrads_[idx] = removed_fillers_.prevSLPSumGrads[saved];

    curCoordi_[idx] = removed_fillers_.curCoordi[saved];
    nextCoordi_[idx] = removed_fillers_.nextCoordi[saved];
    initCoordi_[idx] = removed_fillers_.initCoordi[saved];

    snapshotCoordi_[idx] = removed_fillers_.snapshotCoordi[saved];
    snapshotSLPCoordi_[idx] = removed_fillers_.snapshotSLPCoordi[saved];
    snapshotSLPSumGrads_[idx] = removed_fillers_.snapshotSLPSumGrads[saved];
    snapshotPrevSLPSumGrads_[idx]
        = removed_fillers_.snapshotPrevSLPSumGrads[saved];

    totalFillerArea_ += getFillerCellArea();
  }

  size_t num_fill_after = fillerStor_.size();
  int64_t area_after = totalFillerArea_;

  double rel_count_change
      = (num_fill_before > 0)
            ? (static_cast<double>(num_fill_after - num_fill_before)
               / num_fill_before)
                  * 100.0
            : 0.0;

  double rel_area_change = (area_before > 0)
                               ? (static_cast<double>(area_after - area_before)
                                  / static_cast<double>(area_before))
                                     * 100.0
                               : 0.0;

  dbBlock* block = pb_->db()->getChip()->getBlock();
  double area_before_um = block->dbuAreaToMicrons(area_before);
  double area_after_um = block->dbuAreaToMicrons(area_after);

  debugPrint(log_,
             GPL,
             "routability",
             1,
             "Number of fillers before restoration {} and after {} . Relative "
             "change: {:+.2f}%%",
             num_fill_before,
             num_fill_after,
             rel_count_change);

  debugPrint(log_,
             GPL,
             "routability",
             1,
             "Total filler area before restoration {:.2f} and after {:.2f} "
             "(um^2). Relative change: {:+.2f}%%",
             area_before_um,
             area_after_um,
             rel_area_change);

  removed_fillers_.clear();

  // Symmetric with cutFillerCells: nb_gcells_ has grown back; rebuild the
  // GPU device context against the new size.
  rebuildNbDeviceCtx();
}

void NesterovBase::redistributeFillerCells()
{
  // Reads and overwrites the per-filler host vectors below directly; they
  // must be fresh first. Mirrors the very first line of cutFillerCells().
  pullCoordsFromDevice();

  if (fillerStor_.empty()) {
    return;
  }

  dbBlock* block = pb_->db()->getChip()->getBlock();

  // Free capacity per bin (filler area is excluded)
  SoaPool<Bin>& bins = getBins();
  std::vector<double> free_capacity(bins.size(), 0.0);
  double total_free_capacity = 0.0;
  for (size_t b = 0; b < bins.size(); ++b) {
    const Bin bin = bins[b];
    const double scaled_bin_area
        = static_cast<double>(bin.getBinArea()) * bin.getTargetDensity();
    const double free = scaled_bin_area
                        - static_cast<double>(bin.instPlacedArea())
                        - static_cast<double>(bin.getNonPlaceArea());
    free_capacity[b] = std::max(0.0, free);
    total_free_capacity += free_capacity[b];
  }

  const size_t num_fillers = fillerStor_.size();
  const double free_capacity_um2
      = block->dbuAreaToMicrons(static_cast<int64_t>(total_free_capacity));
  const double filler_area_um2 = block->dbuAreaToMicrons(totalFillerArea_);
  if (total_free_capacity <= 0.0
      || total_free_capacity < static_cast<double>(totalFillerArea_)) {
    log_->warn(GPL,
               332,
               "Not enough free bin capacity ({:.3f} um^2) to redistribute "
               "{} filler cells ({:.3f} um^2); leaving filler positions "
               "unchanged.",
               free_capacity_um2,
               num_fillers,
               filler_area_um2);
    return;
  }

  // Give every bin an integer filler quota proportional to its free
  // capacity (largest-remainder method, so the quotas sum to exactly
  // num_fillers instead of drifting from independent rounding).
  std::vector<size_t> quota(bins.size(), 0);
  std::vector<double> remainder(bins.size(), 0.0);
  size_t assigned = 0;
  for (size_t b = 0; b < bins.size(); ++b) {
    const double exact = free_capacity[b] / total_free_capacity
                         * static_cast<double>(num_fillers);
    quota[b] = static_cast<size_t>(exact);
    remainder[b] = exact - static_cast<double>(quota[b]);
    assigned += quota[b];
  }
  assigned = std::min(assigned, num_fillers);
  const size_t leftover = num_fillers - assigned;
  if (leftover > 0) {
    std::vector<size_t> order;
    order.reserve(bins.size());
    for (size_t b = 0; b < bins.size(); ++b) {
      order.push_back(b);
    }
    std::partial_sort(
        order.begin(),
        order.begin() + leftover,
        order.end(),
        [&](size_t a, size_t b) { return remainder[a] > remainder[b]; });
    for (size_t k = 0; k < leftover; ++k) {
      quota[order[k]]++;
    }
  }

  // Walk the fillers once, handing them out to bins in quota order.
  size_t bin_idx = 0;
  size_t remaining_in_bin = quota[0];
  size_t repositioned = 0;
  for (size_t i = 0; i < nb_gcells_.size(); ++i) {
    if (!nb_gcells_[i]->isFiller()) {
      continue;
    }
    while (remaining_in_bin == 0 && bin_idx + 1 < bins.size()) {
      ++bin_idx;
      remaining_in_bin = quota[bin_idx];
    }
    if (remaining_in_bin == 0) {
      // Quotas sum to num_fillers, so this should not happen; leave any
      // stragglers where they are rather than crash.
      break;
    }

    const Bin bin = bins[bin_idx];
    SoaRef<GCell> gcell = nb_gcells_[i];
    const int half_dx = gcell->dx() / 2;
    const int half_dy = gcell->dy() / 2;

    // Jitter within the bin instead of always landing on its exact center
    const int range_x = std::max(0, bin.dx() / 2 - half_dx);
    const int range_y = std::max(0, bin.dy() / 2 - half_dy);
    int jitter_x = 0;
    int jitter_y = 0;
    if (range_x > 0) {
      jitter_x = boost::random::uniform_int_distribution<int>(
          -range_x, range_x)(generator_);
    }
    if (range_y > 0) {
      jitter_y = boost::random::uniform_int_distribution<int>(
          -range_y, range_y)(generator_);
    }
    const int cx = bin.cx() + jitter_x;
    const int cy = bin.cy() + jitter_y;
    gcell->setCenterLocation(cx, cy);

    // Update location in NesterovBase
    const FloatPoint pos(static_cast<float>(cx), static_cast<float>(cy));
    curCoordi_[i] = pos;
    curSLPCoordi_[i] = pos;
    prevSLPCoordi_[i] = pos;
    nextCoordi_[i] = pos;
    nextSLPCoordi_[i] = pos;
    initCoordi_[i] = pos;
    snapshotCoordi_[i] = pos;
    snapshotSLPCoordi_[i] = pos;

    // Reset the gradients
    curSLPWireLengthGrads_[i] = FloatPoint();
    curSLPDensityGrads_[i] = FloatPoint();
    curSLPSumGrads_[i] = FloatPoint();

    --remaining_in_bin;
    ++repositioned;
  }
  updateGCellDensityCenterLocation(curCoordi_);
  updateDensityFieldBin();

#ifdef ENABLE_GPU
  // The loop above wrote the new filler positions to the host vectors only;
  // push them to the device context (built earlier, before this call, by
  // Replace::initNesterovPlace) so the Nesterov loop does not start from the
  // pre-redistribution filler positions. Mirrors revertToSnapshot().
  if (nb_device_ctx_) {
    nb_device_ctx_->syncCoordsToDevice(curSLPCoordi_,
                                       prevSLPCoordi_,
                                       curCoordi_,
                                       curSLPSumGrads_,
                                       prevSLPSumGrads_);
    commitCoordsToDeviceState(SlpSlot::Cur);
    host_coords_fresh_ = true;
  }
#endif

  log_->info(GPL,
             333,
             "Redistributed {} filler cells into free bin capacity ({:.3f} "
             "um^2 available, {:.3f} um^2 needed).",
             repositioned,
             free_capacity_um2,
             filler_area_um2);
}

void NesterovBaseCommon::destroyCbkGNet(odb::dbNet* db_net)
{
  pin_gradients_valid_ = false;
  debugPrint(log_, GPL, "callbacks", 3, "NBC destroyGNet");
  auto db_it = db_net_to_index_map_.find(db_net);
  if (db_it == db_net_to_index_map_.end()) {
    log_->error(GPL,
                308,
                "db_net not found in db_net_to_NBC_index_map_ for net: {}",
                db_net->getName());
    return;
  }

  size_t index_remove = db_it->second;
  size_t last_index = gNetStor_.size() - 1;

  if (index_remove > last_index) {
    log_->error(GPL,
                309,
                "index {} out of bounds for gNetStor_ (max: {})",
                index_remove,
                last_index);
  }

  if (index_remove != last_index) {
    gNetStor_.swapRows(index_remove, last_index);

    // Update index map for the swapped net
    odb::dbNet* swapped_net
        = gNetStor_[index_remove].getPbNets()[0]->getDbNet();
    db_net_to_index_map_[swapped_net] = index_remove;
  }

  gNetStor_.pop_back();
  db_net_to_index_map_.erase(db_it);
}

void NesterovBaseCommon::destroyCbkITerm(odb::dbITerm* db_iterm)
{
  pin_gradients_valid_ = false;
  debugPrint(log_, GPL, "callbacks", 3, "NBC destroyITerm");
  auto db_it = db_iterm_to_index_map_.find(db_iterm);
  if (db_it != db_iterm_to_index_map_.end()) {
    size_t last_index = gPinStor_.size() - 1;
    size_t index_remove = db_it->second;

    if (index_remove > last_index) {
      log_->error(GPL,
                  310,
                  "index {} out of bounds for gPinStor_ (max:{})",
                  index_remove,
                  last_index);
    }
    if (index_remove != last_index) {
      gPinStor_.swapRows(index_remove, last_index);
      odb::dbITerm* swapped_iterm
          = gPinStor_[index_remove].getPbPin()->getDbITerm();
      db_iterm_to_index_map_[swapped_iterm] = index_remove;
    }
    gPinStor_.pop_back();
    db_iterm_to_index_map_.erase(db_it);

  } else {
    log_->error(GPL,
                311,
                "db_iterm not found in db_iterm_map_ for iterm: {}",
                db_iterm->getMTerm()->getName());
  }
}

void NesterovBase::swapAndPop(PointColumns& vec,
                              size_t remove_index,
                              size_t last_index)
{
  if (vec.empty()) {
    debugPrint(
        log_, GPL, "callbacks", 1, "Warn Attempted to pop from empty vector.");
    return;
  }

  if (remove_index >= vec.size()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "remove_index {} out of bounds for vector size {}.",
               remove_index,
               vec.size());
    return;
  }

  if (remove_index != last_index) {
    vec.swapRows(remove_index, last_index);
  }
  vec.pop_back();
}

void NesterovBase::swapAndPopParallelVectors(size_t remove_index,
                                             size_t last_index)
{
  debugPrint(log_,
             GPL,
             "callbacks",
             3,
             "Swapping and popping parallel vectors with remove_index {} and "
             "last_index {}",
             remove_index,
             last_index);

  // Avoid modifying this if snapshot has not been saved yet.
  if (curSLPCoordi_.size() == snapshotCoordi_.size()) {
    swapAndPop(snapshotCoordi_, remove_index, last_index);
    swapAndPop(snapshotSLPCoordi_, remove_index, last_index);
    swapAndPop(snapshotSLPSumGrads_, remove_index, last_index);
    swapAndPop(snapshotPrevSLPSumGrads_, remove_index, last_index);
  }
  swapAndPop(curSLPCoordi_, remove_index, last_index);
  swapAndPop(curSLPWireLengthGrads_, remove_index, last_index);
  swapAndPop(curSLPDensityGrads_, remove_index, last_index);
  swapAndPop(curSLPSumGrads_, remove_index, last_index);
  swapAndPop(nextSLPCoordi_, remove_index, last_index);
  swapAndPop(nextSLPWireLengthGrads_, remove_index, last_index);
  swapAndPop(nextSLPDensityGrads_, remove_index, last_index);
  swapAndPop(nextSLPSumGrads_, remove_index, last_index);
  swapAndPop(prevSLPCoordi_, remove_index, last_index);
  swapAndPop(prevSLPWireLengthGrads_, remove_index, last_index);
  swapAndPop(prevSLPDensityGrads_, remove_index, last_index);
  swapAndPop(prevSLPSumGrads_, remove_index, last_index);
  swapAndPop(curCoordi_, remove_index, last_index);
  swapAndPop(nextCoordi_, remove_index, last_index);
  swapAndPop(initCoordi_, remove_index, last_index);
}

void NesterovBase::rebindHandleIndex(size_t nb_index)
{
  // Which map to touch follows from the storage the handle names, not from what
  // the GCell happens to hold. The handle is already registered, so a missing
  // key is a bug: report it instead of inserting a second entry, which would
  // later resolve to a popped nb_gcells_ slot.
  GCellHandle& handle = nb_gcells_[nb_index];
  const size_t stor_index = handle.getStorageIndex();

  if (handle.isNesterovBaseCommon()) {
    odb::dbInst* db_inst = handle->insts()[0]->dbInst();
    auto it = db_inst_to_nb_index_.find(db_inst);
    if (it == db_inst_to_nb_index_.end()) {
      debugPrint(log_,
                 GPL,
                 "callbacks",
                 1,
                 "rebindHandleIndex: dbInst {} missing from "
                 "db_inst_to_nb_index_",
                 db_inst->getName());
      return;
    }
    it->second = nb_index;
    return;
  }

  auto it = filler_stor_index_to_nb_index_.find(stor_index);
  if (it == filler_stor_index_to_nb_index_.end()) {
    debugPrint(log_,
               GPL,
               "callbacks",
               1,
               "rebindHandleIndex: filler storage index {} missing from "
               "filler_stor_index_to_nb_index_",
               stor_index);
    return;
  }
  it->second = nb_index;
}

void NesterovBase::appendParallelVectors()
{
  if (curSLPCoordi_.size() == snapshotCoordi_.size()) {
    snapshotCoordi_.emplace_back();
    snapshotSLPCoordi_.emplace_back();
    snapshotSLPSumGrads_.emplace_back();
    snapshotPrevSLPSumGrads_.emplace_back();
  }
  curSLPCoordi_.emplace_back();
  curSLPWireLengthGrads_.emplace_back();
  curSLPDensityGrads_.emplace_back();
  curSLPSumGrads_.emplace_back();
  nextSLPCoordi_.emplace_back();
  nextSLPWireLengthGrads_.emplace_back();
  nextSLPDensityGrads_.emplace_back();
  nextSLPSumGrads_.emplace_back();
  prevSLPCoordi_.emplace_back();
  prevSLPWireLengthGrads_.emplace_back();
  prevSLPDensityGrads_.emplace_back();
  prevSLPSumGrads_.emplace_back();
  curCoordi_.emplace_back();
  nextCoordi_.emplace_back();
  initCoordi_.emplace_back();
}

void NesterovBaseCommon::printGCells()
{
  log_->report("gCellStor_.size():{}", gCellStor_.size());
  for (size_t i = 0; i < gCellStor_.size(); ++i) {
    log_->reportLiteral(fmt::format("idx:{}", i));
    gCellStor_[i].print(log_);
  }
}

void NesterovBaseCommon::printGPins()
{
  for (auto gpin : gPinStor_) {
    gpin.print(log_);
  }
}

void NesterovBase::appendGCellCSVNote(const std::string& filename,
                                      int iteration,
                                      const std::string& message) const
{
  std::ofstream file(filename, std::ios::app);
  if (!file.is_open()) {
    log_->report("Could not open CSV file for appending message: {}", filename);
    return;
  }

  file << "# NOTE @ iteration " << iteration << ": " << message << "\n";
  file.close();
}

void NesterovBase::writeGCellVectorsToCSV(const std::string& filename,
                                          int iteration,
                                          int start_iteration,
                                          int iteration_stride,
                                          int gcell_index_stride) const
{
  if (iteration != 0
      && (iteration < start_iteration || iteration % iteration_stride != 0)) {
    return;
  }

  bool file_exists = std::ifstream(filename).good();
  std::ofstream file(filename, std::ios::app);
  if (!file.is_open()) {
    file.open(filename, std::ios::out | std::ios::app);
    if (!file.is_open()) {
      log_->report("Could not create or open file: {}", filename);
      return;
    }
  }

  // Write header only if file didn't exist before
  if (!file_exists) {
    file << "iteration,index,name";
    file << ",insts_size,gPins_size";
    file << ",lx,ly,ux,uy";
    file << ",dLx,dLy,dUx,dUy";
    file << ",densityScale,gradientX,gradientY";

    auto add_header = [&](const std::string& name) {
      file << "," << name << "_x" << "," << name << "_y";
    };

    add_header("curSLPCoordi");
    add_header("curSLPWireLengthGrads");
    add_header("curSLPDensityGrads");
    add_header("curSLPSumGrads");

    add_header("nextSLPCoordi");
    add_header("nextSLPWireLengthGrads");
    add_header("nextSLPDensityGrads");
    add_header("nextSLPSumGrads");

    add_header("prevSLPCoordi");
    add_header("prevSLPWireLengthGrads");
    add_header("prevSLPDensityGrads");
    add_header("prevSLPSumGrads");

    add_header("curCoordi");
    add_header("nextCoordi");
    add_header("initCoordi");

    add_header("snapshotCoordi");
    add_header("snapshotSLPCoordi");
    add_header("snapshotSLPSumGrads");
    add_header("snapshotPrevSLPSumGrads");

    file << "\n";
  }

  size_t num_rows = curSLPCoordi_.size();

  for (size_t i = 0; i < num_rows; i += gcell_index_stride) {
    file << iteration << "," << i;
    file << "," << nb_gcells_[i]->getName();
    nb_gcells_[i]->writeAttributesToCSV(file);
    // file << "," << nb_gcells_[i]->insts().size() << "," <<
    // nb_gcells_[i]->gPins().size();

    auto add_value = [&](const PointColumns& vec) {
      file << "," << vec[i].x << "," << vec[i].y;
    };

    add_value(curSLPCoordi_);
    add_value(curSLPWireLengthGrads_);
    add_value(curSLPDensityGrads_);
    add_value(curSLPSumGrads_);

    add_value(nextSLPCoordi_);
    add_value(nextSLPWireLengthGrads_);
    add_value(nextSLPDensityGrads_);
    add_value(nextSLPSumGrads_);

    add_value(prevSLPCoordi_);
    add_value(prevSLPWireLengthGrads_);
    add_value(prevSLPDensityGrads_);
    add_value(prevSLPSumGrads_);

    add_value(curCoordi_);
    add_value(nextCoordi_);
    add_value(initCoordi_);

    if (snapshotCoordi_.size() == curSLPCoordi_.size()) {
      add_value(snapshotCoordi_);
      add_value(snapshotSLPCoordi_);
      add_value(snapshotSLPSumGrads_);
      add_value(snapshotPrevSLPSumGrads_);
    }

    file << "\n";
  }

  file.close();
}

#ifdef ENABLE_GPU
static float getOverlapDensityArea(const Bin& bin, SoaRef<GCell> cell)
{
  const int rectLx = std::max(bin.lx(), cell->dLx());
  const int rectLy = std::max(bin.ly(), cell->dLy());
  const int rectUx = std::min(bin.ux(), cell->dUx());
  const int rectUy = std::min(bin.uy(), cell->dUy());

  if (rectLx >= rectUx || rectLy >= rectUy) {
    return 0;
  }
  return static_cast<float>(rectUx - rectLx)
         * static_cast<float>(rectUy - rectLy);
}
#endif

static int64_t getOverlapArea(SoaRef<Bin> bin,
                              SoaRef<Instance> inst,
                              int dbu_per_micron)
{
  int rectLx = std::max(bin->lx(), inst->lx()),
      rectLy = std::max(bin->ly(), inst->ly()),
      rectUx = std::min(bin->ux(), inst->ux()),
      rectUy = std::min(bin->uy(), inst->uy());

  if (rectLx >= rectUx || rectLy >= rectUy) {
    return 0;
  }

  if (inst->isMacro()) {
    const float meanX = (inst->cx() - inst->lx()) / (float) dbu_per_micron;
    const float meanY = (inst->cy() - inst->ly()) / (float) dbu_per_micron;

    // For the bivariate normal distribution, we are using
    // the shifted means of X and Y.
    // Sigma is used as the mean/4 for both dimensions
    const biNormalParameters i
        = {meanX,
           meanY,
           meanX / 6,
           meanY / 6,
           (rectLx - inst->lx()) / (float) dbu_per_micron,
           (rectLy - inst->ly()) / (float) dbu_per_micron,
           (rectUx - inst->lx()) / (float) dbu_per_micron,
           (rectUy - inst->ly()) / (float) dbu_per_micron};

    const float original = static_cast<float>(rectUx - rectLx)
                           * static_cast<float>(rectUy - rectLy);
    const float scaled = calculateBiVariateNormalCDF(i)
                         * static_cast<float>(inst->ux() - inst->lx())
                         * static_cast<float>(inst->uy() - inst->ly());

    // For heavily dense regions towards the center of the macro,
    // we are using an upper limit of 1.10*(overlap) between the macro
    // and the bin.
    if (scaled >= original) {
      return std::min<float>(scaled, original * 1.10);
    }
    // If the scaled value is smaller than the actual overlap
    // then use the original overlap value instead.
    // This is implemented to prevent cells from being placed
    // at the outer sides of the macro.
    return original;
  }
  return static_cast<int64_t>(rectUx - rectLx)
         * static_cast<int64_t>(rectUy - rectLy);
}

// A function that does 2D integration to the density function of a
// bivariate normal distribution with 0 correlation.
// Essentially, the function being integrated is the product
// of 2 1D probability density functions (for x and y). The means and standard
// deviation of the probablity density functions are parametarized. In this
// function, I am using the closed-form solution of the integration. The limits
// of integration are lx->ux and ly->uy For reference: the equation that is
// being integrated is:
//      (1/(2*pi*sigmaX*sigmaY))*e^(-(y-meanY)^2/(2*sigmaY*sigmaY))*e^(-(x-meanX)^2/(2*sigmaX*sigmaX))
static float calculateBiVariateNormalCDF(biNormalParameters i)
{
  const float x1 = (i.meanX - i.lx) / (std::sqrt(2) * i.sigmaX);
  const float x2 = (i.meanX - i.ux) / (std::sqrt(2) * i.sigmaX);

  const float y1 = (i.meanY - i.ly) / (std::sqrt(2) * i.sigmaY);
  const float y2 = (i.meanY - i.uy) / (std::sqrt(2) * i.sigmaY);

  return 0.25
         * (std::erf(x1) * std::erf(y1) + std::erf(x2) * std::erf(y2)
            - std::erf(x1) * std::erf(y2) - std::erf(x2) * std::erf(y1));
}
//
// https://codingforspeed.com/using-faster-exponential-approximation/
static float fastExp(float exp)
{
  exp = 1.0f + exp / 1024.0f;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  exp *= exp;
  return exp;
}

static float getDistance(const PointColumns& a,
                         const PointColumns& b,
                         PointColumns& scratch,
                         int threads)
{
  const size_t n = a.size();
  if (n == 0) {
    return 0.0f;
  }
  const float* ax = a.x().data();
  const float* ay = a.y().data();
  const float* bx = b.x().data();
  const float* by = b.y().data();

  // Fixed-block deterministic parallel reduction: eliminates the full-array
  // scratch write/read round-trip while remaining 100% invariant to thread count.
  constexpr size_t kBlock = 1024;
  const size_t num_blocks = (n + kBlock - 1) / kBlock;
  scratch.resize(num_blocks);
  float* block_sums = scratch.x().data();
#pragma omp parallel for num_threads(threads) schedule(static) \
    if (threads > 1 && num_blocks >= 4)
  for (size_t blk = 0; blk < num_blocks; ++blk) {
    const size_t begin = blk * kBlock;
    const size_t end = std::min(begin + kBlock, n);
    float local_sum = 0.0f;
    for (size_t i = begin; i < end; ++i) {
      const float dx = ax[i] - bx[i];
      const float dy = ay[i] - by[i];
      local_sum += dx * dx;
      local_sum += dy * dy;
    }
    block_sums[blk] = local_sum;
  }
  float sumDistance = 0.0f;
  for (size_t blk = 0; blk < num_blocks; ++blk) {
    sumDistance += block_sums[blk];
  }

  return std::sqrt(sumDistance / (2.0 * n));
}

static float getSecondNorm(const PointColumns& a)
{
  float norm = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    const auto coordi = a[i];
    norm += coordi.x * coordi.x + coordi.y * coordi.y;
  }
  return std::sqrt(norm / (2.0 * a.size()));
}
}  // namespace gpl
