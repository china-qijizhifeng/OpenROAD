// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "defout_impl.h"

#include <sys/stat.h>

#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ios>
#include <limits>
#include <list>
#include <map>
#include <optional>
#include <ostream>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <variant>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "odb/PtrSetMap.h"
#include "odb/db.h"
#include "odb/dbMap.h"
#include "odb/dbObject.h"
#include "odb/dbSet.h"
#include "odb/dbTypes.h"
#include "odb/dbWireCodec.h"
#include "odb/defout.h"
#include "odb/geom.h"
#include "utl/Logger.h"
#include "utl/ScopedTemporaryFile.h"

namespace odb {

namespace {

std::string getPinName(dbBTerm* bterm)
{
  return bterm->getName();
}

std::string getPinName(dbITerm* iterm)
{
  return iterm->getMTerm()->getName();
}

// Format a scan chain start/stop pin for DEF output.
// BTerm: "PIN <pinname>", ITerm: "<instname> <pinname>"
std::string getScanPinDef(dbBTerm* bterm)
{
  return fmt::format("PIN {}", bterm->getName());
}

std::string getScanPinDef(dbITerm* iterm)
{
  return fmt::format(
      "{} {}", iterm->getInst()->getName(), iterm->getMTerm()->getName());
}

static const int max_name_length = 256;

template <typename T>
std::vector<T*> sortedSet(dbSet<T>& to_sort)
{
  struct NamedObj
  {
    const char* name;
    T* obj;
  };
  std::vector<NamedObj> named;
  named.reserve(to_sort.size());
  for (T* obj : to_sort) {
    named.push_back({obj->getConstName(), obj});
  }
  std::sort(
      named.begin(), named.end(), [](const NamedObj& a, const NamedObj& b) {
        return std::strcmp(a.name, b.name) < 0;
      });
  std::vector<T*> sorted;
  sorted.reserve(named.size());
  for (const NamedObj& entry : named) {
    sorted.push_back(entry.obj);
  }
  return sorted;
}

inline void appendInt(std::string& out, int value)
{
  char buf[16];
  auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), value);
  out.append(buf, static_cast<size_t>(ptr - buf));
}

inline void appendUInt(std::string& out, uint32_t value)
{
  char buf[16];
  auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), value);
  out.append(buf, static_cast<size_t>(ptr - buf));
}

template <typename Item, typename FormatFn>
void writeFormattedChunks(std::ostream& out,
                          const std::vector<Item>& items,
                          size_t est_bytes_per_item,
                          FormatFn&& format_item)
{
  const size_t n = items.size();
  if (n == 0) {
    return;
  }

  constexpr size_t kMinParallelItems = 2048;
  size_t num_chunks = 1;
#ifdef _OPENMP
  const int max_threads = omp_get_max_threads();
  if (max_threads > 1 && n >= kMinParallelItems) {
    num_chunks = std::min<size_t>(static_cast<size_t>(max_threads) * 4,
                                  (n + 511) / 512);
  }
#endif

  if (num_chunks <= 1) {
    std::string buf;
    buf.reserve(n * est_bytes_per_item);
    for (size_t i = 0; i < n; ++i) {
      format_item(items[i], buf);
    }
    out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    return;
  }

  std::vector<std::string> chunks(num_chunks);
  const size_t chunk_size = (n + num_chunks - 1) / num_chunks;

#pragma omp parallel for schedule(dynamic, 1)
  for (size_t c = 0; c < num_chunks; ++c) {
    const size_t begin = c * chunk_size;
    if (begin >= n) {
      continue;
    }
    const size_t end = std::min(n, begin + chunk_size);
    std::string& buf = chunks[c];
    buf.reserve((end - begin) * est_bytes_per_item);
    for (size_t i = begin; i < end; ++i) {
      format_item(items[i], buf);
    }
  }

  for (const std::string& buf : chunks) {
    if (!buf.empty()) {
      out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    }
  }
}

const char* defOrient(const dbOrientType& orient)
{
  switch (orient.getValue()) {
    case dbOrientType::R0:
      return "N";

    case dbOrientType::R90:
      return "W";

    case dbOrientType::R180:
      return "S";

    case dbOrientType::R270:
      return "E";

    case dbOrientType::MY:
      return "FN";

    case dbOrientType::MYR90:
      return "FE";

    case dbOrientType::MX:
      return "FS";

    case dbOrientType::MXR90:
      return "FW";
  }

  return "N";
}

const char* defSigType(const dbSigType& type)
{
  return type.getString();
}
const char* defIoType(const dbIoType& type)
{
  return type.getString();
}

}  // namespace

void DefOut::Impl::selectNet(dbNet* net)
{
  if (!net) {
    return;
  }
  _select_net_list.push_back(net);
}

void DefOut::Impl::selectInst(dbInst* inst)
{
  if (!inst) {
    return;
  }
  _select_inst_list.push_back(inst);
}

bool DefOut::Impl::writeBlock(dbBlock* block, std::ostream& stream)
{
  if (!_select_net_list.empty()) {
    _select_net_map = new dbMap<dbNet, char>(block->getNets());
    for (dbNet* net : _select_net_list) {
      (*_select_net_map)[net] = 1;
      if (net->isSpecial() || net->isMark_1ed()) {
        continue;
      }
      if (!_select_inst_map) {
        _select_inst_map = new dbMap<dbInst, char>(block->getInsts());
      }
      for (dbITerm* iterm : net->getITerms()) {
        dbInst* inst = iterm->getInst();
        (*_select_inst_map)[inst] = 1;
      }
    }
  }

  if (!_select_inst_list.empty()) {
    if (!_select_inst_map) {
      _select_inst_map = new dbMap<dbInst, char>(block->getInsts());
    }
    for (dbInst* inst : _select_inst_list) {
      (*_select_inst_map)[inst] = 1;
    }
  }

  _dist_factor
      = (double) block->getDefUnits() / (double) block->getDbUnitsPerMicron();

  _out = &stream;

  // By default C File*'s are line buffered which means they get dumped on every
  // newline, which is nominally pretty expensive. This makes it so that the
  // writes are buffered according to the block size which on modern systems can
  // be as much as 16kb. DEF's have a lot of newlines, and are large in size
  // which makes writing them really slow with line buffering.
  //
  // The following line disables automatic flushing of the buffer.
  *_out << std::nounitbuf;

  if (_version == DefOut::DEF_5_3) {
    *_out << "VERSION 5.3 ;\n";
  } else if (_version == DefOut::DEF_5_4) {
    *_out << "VERSION 5.4 ;\n";
  } else if (_version == DefOut::DEF_5_5) {
    *_out << "VERSION 5.5 ;\n";
  } else if (_version == DefOut::DEF_5_6) {
    *_out << "VERSION 5.6 ;\n";
  } else if (_version == DefOut::DEF_5_7) {
    *_out << "VERSION 5.7 ;\n";
  } else if (_version == DefOut::DEF_5_8) {
    *_out << "VERSION 5.8 ;\n";
  }
  if (_version < DefOut::DEF_5_6) {
    *_out << "NAMESCASESENSITIVE ON ;\n";
  }
  char hd = block->getHierarchyDelimiter();

  if (hd == 0) {
    hd = '|';
  }

  *_out << "DIVIDERCHAR \"" << hd << "\" ;\n";

  char left_bus, right_bus;
  block->getBusDelimiters(left_bus, right_bus);

  if ((left_bus == 0) || (right_bus == 0)) {
    left_bus = '[';
    right_bus = ']';
  }

  *_out << "BUSBITCHARS \"" << left_bus << right_bus << "\" ;\n";

  std::string bname = block->getName();
  *_out << "DESIGN " << bname << " ;\n";

  *_out << "UNITS DISTANCE MICRONS " << block->getDefUnits() << " ;\n";

  writePropertyDefinitions(block);

  Polygon die_area = block->getDieAreaPolygon();

  if (die_area.isRect()) {
    Rect r = die_area.getEnclosingRect();
    int x1 = defdist(r.xMin());
    int y1 = defdist(r.yMin());
    int x2 = defdist(r.xMax());
    int y2 = defdist(r.yMax());

    if ((x1 != 0) || (y1 != 0) || (x2 != 0) || (y2 != 0)) {
      *_out << "DIEAREA ( " << x1 << " " << y1 << " ) ( " << x2 << " " << y2
            << " ) ;\n";
    }
  } else {
    *_out << "DIEAREA ";
    std::vector<odb::Point> points = die_area.getPoints();
    // ODB ends polygons with a copy of 0 index vertex, in DEF there
    // is an implicit rule that the last vertex is connected to the
    // 0th index. So we skip the last point.
    for (int i = 0; i < points.size() - 1; i++) {
      int x = defdist(points[i].x());
      int y = defdist(points[i].y());
      *_out << "( " << x << " " << y << " ) ";
    }
    *_out << ";\n";
  }

  writeRows(block);
  writeTracks(block);
  writeGCells(block);
  writeVias(block);
  writeNonDefaultRules(block);
  writeRegions(block);
  if (_version == DefOut::DEF_5_8) {
    writeComponentMaskShift(block);
  }
  writeInsts(block);
  writeBTerms(block);
  writePinProperties(block);
  writeBlockages(block);
  writeFills(block);
  writeNets(block);
  writeGroups(block);
  writeScanChains(block);

  *_out << "END DESIGN\n";

  delete _select_net_map;
  delete _select_inst_map;

  _out = nullptr;

  return true;
}

bool DefOut::Impl::writeBlock(dbBlock* block, const char* def_file)
{
  utl::OutStreamHandler stream_handler(def_file, false);
  return writeBlock(block, stream_handler.getStream());
}

void DefOut::Impl::writeRows(dbBlock* block)
{
  for (dbRow* row : block->getRows()) {
    std::string n = row->getName();
    Point origin = row->getOrigin();
    int s = row->getSpacing();
    int c = row->getSiteCount();
    dbSite* site = row->getSite();
    std::string sn = site->getName();
    const char* o = defOrient(row->getOrient());

    *_out << "ROW " << n << " " << sn << " " << defdist(origin.x()) << " "
          << defdist(origin.y()) << " " << o << " ";

    if (row->getDirection() == dbRowDir::VERTICAL) {
      *_out << "DO 1 BY " << c << " STEP 0 " << defdist(s);
    } else {
      *_out << "DO " << c << " BY 1 STEP " << defdist(s) << " 0";
    }

    if (hasProperties(row, ROW)) {
      *_out << " + PROPERTY ";
      writeProperties(row);
    }

    *_out << " ;\n";
  }
}

void DefOut::Impl::writeTracks(dbBlock* block)
{
  for (dbTrackGrid* grid : block->getTrackGrids()) {
    dbTechLayer* layer = grid->getTechLayer();

    const std::string lname = layer->getName();

    for (int i = 0; i < grid->getNumGridPatternsX(); ++i) {
      int orgX, count, step, firstmask;
      bool samemask;
      grid->getGridPatternX(i, orgX, count, step, firstmask, samemask);
      *_out << "TRACKS X " << defdist(orgX) << " DO " << count << " STEP "
            << defdist(step);
      if (firstmask != 0) {
        *_out << " MASK " << firstmask;
        if (samemask) {
          *_out << " SAMEMASK";
        }
      }
      *_out << " LAYER " << lname << " ;\n";
    }

    for (int i = 0; i < grid->getNumGridPatternsY(); ++i) {
      int orgY, count, step, firstmask;
      bool samemask;
      grid->getGridPatternY(i, orgY, count, step, firstmask, samemask);
      *_out << "TRACKS Y " << defdist(orgY) << " DO " << count << " STEP "
            << defdist(step);
      if (firstmask != 0) {
        *_out << " MASK " << firstmask;
        if (samemask) {
          *_out << " SAMEMASK";
        }
      }
      *_out << " LAYER " << lname << " ;\n";
    }
  }
}

void DefOut::Impl::writeGCells(dbBlock* block)
{
  dbGCellGrid* grid = block->getGCellGrid();

  if (grid == nullptr) {
    return;
  }

  int i;

  for (i = 0; i < grid->getNumGridPatternsX(); ++i) {
    int orgX, count, step;
    grid->getGridPatternX(i, orgX, count, step);
    *_out << "GCELLGRID X " << defdist(orgX) << " DO " << count << " STEP "
          << defdist(step) << " ;\n";
  }

  for (i = 0; i < grid->getNumGridPatternsY(); ++i) {
    int orgY, count, step;
    grid->getGridPatternY(i, orgY, count, step);
    *_out << "GCELLGRID Y " << defdist(orgY) << " DO " << count << " STEP "
          << defdist(step) << " ;\n";
  }
}

void DefOut::Impl::writeVias(dbBlock* block)
{
  dbSet<dbVia> vias = block->getVias();

  if (vias.empty()) {
    return;
  }

  int cnt = 0;

  for (dbVia* via : vias) {
    if ((_version >= DefOut::DEF_5_6) && via->isViaRotated()) {
      continue;
    }

    ++cnt;
  }

  *_out << "VIAS " << cnt << " ;\n";

  for (dbVia* via : vias) {
    if ((_version >= DefOut::DEF_5_6) && via->isViaRotated()) {
      continue;
    }

    writeVia(via);
  }

  *_out << "END VIAS\n";
}

void DefOut::Impl::writeVia(dbVia* via)
{
  std::string vname = via->getName();
  *_out << "    - " << vname;
  dbTechViaGenerateRule* rule = via->getViaGenerateRule();

  if ((_version >= DefOut::DEF_5_6) && via->hasParams() && (rule != nullptr)) {
    std::string rname = rule->getName();
    *_out << " + VIARULE " << rname;

    const dbViaParams P = via->getViaParams();

    *_out << " + CUTSIZE " << defdist(P.getXCutSize()) << " "
          << defdist(P.getYCutSize()) << " ";
    std::string top = P.getTopLayer()->getName();
    std::string bot = P.getBottomLayer()->getName();
    std::string cut = P.getCutLayer()->getName();
    *_out << " + LAYERS " << bot << " " << cut << " " << top << " ";
    *_out << " + CUTSPACING " << defdist(P.getXCutSpacing()) << " "
          << defdist(P.getYCutSpacing()) << " ";
    *_out << " + ENCLOSURE " << defdist(P.getXBottomEnclosure()) << " "
          << defdist(P.getYBottomEnclosure()) << " "
          << defdist(P.getXTopEnclosure()) << " "
          << defdist(P.getYTopEnclosure()) << " ";

    if ((P.getNumCutRows() != 1) || (P.getNumCutCols() != 1)) {
      *_out << " + ROWCOL " << P.getNumCutRows() << " " << P.getNumCutCols()
            << " ";
    }

    if ((P.getXOrigin() != 0) || (P.getYOrigin() != 0)) {
      *_out << " + ORIGIN " << defdist(P.getXOrigin()) << " "
            << defdist(P.getYOrigin()) << " ";
    }

    if ((P.getXTopOffset() != 0) || (P.getYTopOffset() != 0)
        || (P.getXBottomOffset() != 0) || (P.getYBottomOffset() != 0)) {
      *_out << " + OFFSET " << defdist(P.getXBottomOffset()) << " "
            << defdist(P.getYBottomOffset()) << " "
            << defdist(P.getXTopOffset()) << " " << defdist(P.getYTopOffset())
            << " ";
    }

    std::string pname = via->getPattern();
    if (strcmp(pname.c_str(), "") != 0) {
      *_out << " + PATTERNNAME " << pname;
    }
  } else {
    std::string pname = via->getPattern();
    if (strcmp(pname.c_str(), "") != 0) {
      *_out << " + PATTERNNAME " << pname;
    }

    int i = 0;

    for (dbBox* box : via->getBoxes()) {
      dbTechLayer* layer = box->getTechLayer();
      int x1 = defdist(box->xMin());
      int y1 = defdist(box->yMin());
      int x2 = defdist(box->xMax());
      int y2 = defdist(box->yMax());

      if ((++i & 7) == 0) {
        *_out << "\n      ";
      }

      *_out << " + RECT " << layer->getName() << " ( " << x1 << " " << y1
            << " ) ( " << x2 << " " << y2 << " )";
    }
  }

  *_out << " ;\n";
}

void DefOut::Impl::writeComponentMaskShift(dbBlock* block)
{
  const std::vector<dbTechLayer*> layers = block->getComponentMaskShift();

  if (layers.empty()) {
    return;
  }

  *_out << "COMPONENTMASKSHIFT ";
  for (dbTechLayer* layer : layers) {
    *_out << layer->getConstName() << " ";
  }
  *_out << ";\n";
}

void DefOut::Impl::writeInsts(dbBlock* block)
{
  dbSet<dbInst> insts = block->getInsts();

  auto sorted_insts = sortedSet(insts);

  std::vector<dbInst*> selected_insts;
  const std::vector<dbInst*>* insts_to_write = &sorted_insts;
  if (_select_inst_map) {
    selected_insts.reserve(sorted_insts.size());
    for (dbInst* inst : sorted_insts) {
      if ((*_select_inst_map)[inst]) {
        selected_insts.push_back(inst);
      }
    }
    insts_to_write = &selected_insts;
  }

  *_out << "COMPONENTS " << insts_to_write->size() << " ;\n";

  writeFormattedChunks(
      *_out, *insts_to_write, 96, [this](dbInst* inst, std::string& buf) {
        formatInst(inst, buf);
      });

  *_out << "END COMPONENTS\n";
}

void DefOut::Impl::writeNonDefaultRules(dbBlock* block)
{
  dbSet<dbTechNonDefaultRule> rules = block->getNonDefaultRules();

  if (rules.empty()) {
    return;
  }

  *_out << "NONDEFAULTRULES " << rules.size() << " ;\n";

  for (dbTechNonDefaultRule* rule : rules) {
    writeNonDefaultRule(rule);
  }

  *_out << "END NONDEFAULTRULES\n";
}

void DefOut::Impl::writeNonDefaultRule(dbTechNonDefaultRule* rule)
{
  std::string name = rule->getName();
  *_out << "    - " << name << "\n";

  if (rule->getHardSpacing()) {
    *_out << "      + HARDSPACING\n";
  }

  std::vector<dbTechLayerRule*> layer_rules;
  rule->getLayerRules(layer_rules);

  for (dbTechLayerRule* rule : layer_rules) {
    writeLayerRule(rule);
  }

  std::vector<dbTechVia*> use_vias;
  rule->getUseVias(use_vias);

  for (dbTechVia* via : use_vias) {
    std::string vname = via->getName();
    *_out << "      + VIA " << vname << "\n";
  }

  std::vector<dbTechViaGenerateRule*> use_rules;
  rule->getUseViaRules(use_rules);

  for (dbTechViaGenerateRule* rule : use_rules) {
    std::string rname = rule->getName();
    *_out << "      + VIARULE " << rname << "\n";
  }

  for (dbTechLayer* layer : rule->getDb()->getTech()->getLayers()) {
    int count;

    if (rule->getMinCuts(layer, count)) {
      std::string lname = layer->getName();
      *_out << "      + MINCUTS " << lname << " " << count << "\n";
    }
  }

  if (hasProperties(rule, NONDEFAULTRULE)) {
    *_out << "    + PROPERTY ";
    writeProperties(rule);
  }

  *_out << "    ;\n";
}

void DefOut::Impl::writeLayerRule(dbTechLayerRule* rule)
{
  dbTechLayer* layer = rule->getLayer();
  std::string name = layer->getName();

  *_out << "      + LAYER " << name;

  *_out << " WIDTH " << defdist(rule->getWidth());

  if (rule->getSpacing()) {
    *_out << " SPACING " << defdist(rule->getSpacing());
  }

  if (rule->getWireExtension() != 0) {
    *_out << " WIREEXTENSION " << defdist(rule->getWireExtension());
  }

  *_out << "\n";
}

void DefOut::Impl::formatInst(dbInst* inst, std::string& out) const
{
  dbMaster* master = inst->getMaster();

  out.append("    - ");
  out.append(inst->getConstName());
  out.push_back(' ');
  out.append(master->getConstName());

  dbSourceType source = inst->getSourceType();

  switch (source.getValue()) {
    case dbSourceType::NONE:
      break;

    case dbSourceType::NETLIST:
      out.append(" + SOURCE NETLIST");
      break;

    case dbSourceType::DIST:
      out.append(" + SOURCE DIST");
      break;

    case dbSourceType::USER:
      out.append(" + SOURCE USER");
      break;

    case dbSourceType::TIMING:
      out.append(" + SOURCE TIMING");
      break;

    case dbSourceType::TEST:
      break;
  }

  int x, y;
  inst->getLocation(x, y);
  x = defdist(x);
  y = defdist(y);

  const char* orient = defOrient(inst->getOrient());
  dbPlacementStatus status = inst->getPlacementStatus();

  switch (status.getValue()) {
    case dbPlacementStatus::NONE:
      break;

    case dbPlacementStatus::UNPLACED: {
      out.append(" + UNPLACED");
      break;
    }

    case dbPlacementStatus::SUGGESTED:
    case dbPlacementStatus::PLACED: {
      out.append(" + PLACED ( ");
      appendInt(out, x);
      out.push_back(' ');
      appendInt(out, y);
      out.append(" ) ");
      out.append(orient);
      break;
    }

    case dbPlacementStatus::LOCKED:
    case dbPlacementStatus::FIRM: {
      out.append(" + FIXED ( ");
      appendInt(out, x);
      out.push_back(' ');
      appendInt(out, y);
      out.append(" ) ");
      out.append(orient);
      break;
    }

    case dbPlacementStatus::COVER: {
      out.append(" + COVER ( ");
      appendInt(out, x);
      out.push_back(' ');
      appendInt(out, y);
      out.append(" ) ");
      out.append(orient);
      break;
    }
  }

  if (inst->getWeight() != 0) {
    out.append(" + WEIGHT ");
    appendInt(out, inst->getWeight());
  }

  dbRegion* region = inst->getRegion();

  if (region) {
    if (!region->getBoundaries().empty()) {
      out.append(" + REGION ");
      out.append(region->getName());
    }
  }

  if (hasProperties(inst, COMPONENT)) {
    out.append(" + PROPERTY ");
    formatProperties(inst, out);
  }

  if (_version >= DefOut::DEF_5_6) {
    dbBox* box = inst->getHalo();

    if (box) {
      int left = defdist(box->xMin());
      int bottom = defdist(box->yMin());
      int right = defdist(box->xMax());
      int top = defdist(box->yMax());

      out.append(" + HALO ");
      if (box->isSoft()) {
        out.append("SOFT ");
      }
      appendInt(out, left);
      out.push_back(' ');
      appendInt(out, bottom);
      out.push_back(' ');
      appendInt(out, right);
      out.push_back(' ');
      appendInt(out, top);
    }
  }

  out.append(" ;\n");
}

void DefOut::Impl::writeBTerms(dbBlock* block)
{
  dbSet<dbBTerm> bterms = block->getBTerms();

  if (bterms.empty()) {
    return;
  }

  uint32_t n = 0;

  for (dbBTerm* bterm : bterms) {
    dbNet* net = bterm->getNet();

    if (net && _select_net_map && !(*_select_net_map)[net]) {
      continue;
    }

    ++n;
  }

  *_out << "PINS " << n << " ;\n";

  for (dbBTerm* bterm : sortedSet(bterms)) {
    dbNet* net = bterm->getNet();
    if (net && _select_net_map && !(*_select_net_map)[net]) {
      continue;
    }
    writeBTerm(bterm);
  }

  *_out << "END PINS\n";
}

void DefOut::Impl::writeRegions(dbBlock* block)
{
  dbSet<dbRegion> regions = block->getRegions();

  uint32_t cnt = 0;

  for (dbRegion* region : regions) {
    dbSet<dbBox> boxes = region->getBoundaries();

    if (!boxes.empty()) {
      ++cnt;
    }
  }

  if (cnt == 0) {
    return;
  }

  *_out << "REGIONS " << cnt << " ;\n";

  for (dbRegion* region : regions) {
    dbSet<dbBox> boxes = region->getBoundaries();

    if (boxes.empty()) {
      continue;
    }

    std::string name = region->getName();
    *_out << "    - " << name;

    int cnt = 0;

    for (dbBox* box : boxes) {
      if ((cnt & 0x3) == 0x3) {
        *_out << "\n        ";
      }

      *_out << " ( " << defdist(box->xMin()) << " " << defdist(box->yMin())
            << " ) ( " << defdist(box->xMax()) << " " << defdist(box->yMax())
            << " )";
      ++cnt;
    }

    switch ((dbRegionType::Value) region->getRegionType()) {
      case dbRegionType::INCLUSIVE:
        break;

      case dbRegionType::EXCLUSIVE:
        *_out << " + TYPE FENCE";
        break;

      case dbRegionType::SUGGESTED:
        *_out << " + TYPE GUIDE";
        break;
    }

    if (hasProperties(region, REGION)) {
      *_out << " + PROPERTY ";
      writeProperties(region);
    }

    *_out << " ;\n";
  }

  *_out << "END REGIONS\n";
}

void DefOut::Impl::writeGroups(dbBlock* block)
{
  auto groups = block->getGroups();
  uint32_t cnt = 0;
  for (auto group : groups) {
    if (!group->getInsts().empty()) {
      cnt++;
    }
  }
  if (cnt == 0) {
    return;
  }
  *_out << "GROUPS " << cnt << " ;\n";

  for (auto group : groups) {
    if (group->getInsts().empty()) {
      continue;
    }
    std::string name = group->getName();
    *_out << "    - " << name;

    cnt = 0;

    for (dbInst* inst : group->getInsts()) {
      if ((cnt & 0x3) == 0x3) {
        *_out << "\n        ";
      }

      std::string name = inst->getName();

      *_out << " " << name;
      ++cnt;
    }

    dbRegion* parent = group->getRegion();

    // The semantic is: if the parent region has boundaries then it is a DEF
    // region.
    if (parent) {
      dbSet<dbBox> rboxes = parent->getBoundaries();

      if (!rboxes.empty()) {
        std::string rname = parent->getName();
        *_out << " + REGION " << rname;
      }
    }

    if (hasProperties(group, GROUP)) {
      *_out << " + PROPERTY ";
      writeProperties(group);
    }

    *_out << " ;\n";
  }

  *_out << "END GROUPS\n";
}

void DefOut::Impl::writeScanChains(dbBlock* block)
{
  dbDft* dft = block->getDft();
  dbSet<dbScanChain> scan_chains = dft->getScanChains();
  if (scan_chains.empty()) {
    // If we don't have scan chains we have nothing to print
    return;
  }
  *_out << "\nSCANCHAINS " << scan_chains.size() << " ;\n\n";

  for (dbScanChain* scan_chain : dft->getScanChains()) {
    dbSet<dbScanPartition> scan_partitions = scan_chain->getScanPartitions();
    int chain_suffix = 0;
    for (dbScanPartition* scan_partition : scan_partitions) {
      bool already_printed_floating = false;
      bool already_printed_ordered = false;
      const std::string chain_name
          = scan_partitions.size() == 1
                ? scan_chain->getName()
                : fmt::format("{}_{}", scan_chain->getName(), chain_suffix);

      const std::string start_pin
          = std::visit([](auto&& pin) { return getScanPinDef(pin); },
                       scan_chain->getScanIn());
      const std::string stop_pin
          = std::visit([](auto&& pin) { return getScanPinDef(pin); },
                       scan_chain->getScanOut());

      *_out << "- " << chain_name << "\n";
      *_out << "+ START " << start_pin << "\n";

      for (dbScanList* scan_list : scan_partition->getScanLists()) {
        dbSet<dbScanInst> scan_insts = scan_list->getScanInsts();
        if (scan_insts.size() == 1 && !already_printed_floating) {
          *_out << "+ FLOATING\n";
          already_printed_floating = true;
          already_printed_ordered = false;
        } else if (scan_insts.size() > 1 && !already_printed_ordered) {
          *_out << "+ ORDERED\n";
          already_printed_floating = false;
          already_printed_ordered = true;
        }

        for (dbScanInst* scan_inst : scan_insts) {
          dbScanInst::AccessPins access_pins = scan_inst->getAccessPins();
          const std::string scan_in_name = std::visit(
              [](auto&& pin) { return getPinName(pin); }, access_pins.scan_in);
          const std::string scan_out_name = std::visit(
              [](auto&& pin) { return getPinName(pin); }, access_pins.scan_out);
          *_out << "  " << scan_inst->getInst()->getName() << " ( IN "
                << scan_in_name << " ) ( OUT " << scan_out_name << " )\n";
        }
      }
      *_out << "+ PARTITION " << scan_partition->getName() << "\n";
      *_out << "+ STOP " << stop_pin << " ;\n\n";
      ++chain_suffix;
    }
  }

  *_out << "END SCANCHAINS\n\n";
}

void DefOut::Impl::writeBTerm(dbBTerm* bterm)
{
  dbNet* net = bterm->getNet();
  if (net) {
    dbSet<dbBPin> bpins = bterm->getBPins();

    if (!bpins.empty()) {
      int cnt = 0;

      for (dbBPin* bpin : bpins) {
        writeBPin(bpin, cnt++);
      }

      *_out << " ;\n";

      return;
    }

    std::string bname = bterm->getName();

    std::string nname = net->getName();
    *_out << "    - " << bname << " + NET " << nname;

    if (bterm->isSpecial()) {
      *_out << " + SPECIAL";
    }

    *_out << " + DIRECTION " << defIoType(bterm->getIoType());

    if (_version >= DefOut::DEF_5_6) {
      dbBTerm* supply = bterm->getSupplyPin();

      if (supply) {
        std::string pname = supply->getName();
        *_out << " + SUPPLYSENSITIVITY " << pname;
      }

      dbBTerm* ground = bterm->getGroundPin();

      if (ground) {
        std::string pname = ground->getName();
        *_out << " + GROUNDSENSITIVITY " << pname;
      }
    }

    const char* sig_type = defSigType(bterm->getSigType());
    *_out << " + USE " << sig_type;

    *_out << " ;\n";
  } else {
    _logger->warn(utl::ODB,
                  173,
                  "warning: pin {} skipped because it has no net",
                  bterm->getConstName());
  }
}

void DefOut::Impl::writeBPin(dbBPin* bpin, int cnt)
{
  dbBTerm* bterm = bpin->getBTerm();
  dbNet* net = bterm->getNet();
  std::string bname = bterm->getName();

  if (cnt == 0 || _version <= DefOut::DEF_5_6) {
    std::string nname = net->getName();
    if (cnt == 0) {
      *_out << "    - " << bname << " + NET " << nname;
    } else {
      *_out << "    - " << bname << ".extra" << cnt << " + NET " << nname;
    }

    if (bterm->isSpecial()) {
      *_out << " + SPECIAL";
    }

    *_out << " + DIRECTION " << defIoType(bterm->getIoType());

    if (_version >= DefOut::DEF_5_6) {
      dbBTerm* supply = bterm->getSupplyPin();

      if (supply) {
        std::string pname = supply->getName();
        *_out << " + SUPPLYSENSITIVITY " << pname;
      }

      dbBTerm* ground = bterm->getGroundPin();

      if (ground) {
        std::string pname = ground->getName();
        *_out << " + GROUNDSENSITIVITY " << pname;
      }
    }

    *_out << " + USE " << defSigType(bterm->getSigType());
  }

  *_out << "\n      ";

  if (_version > DefOut::DEF_5_6) {
    *_out << "+ PORT";
  }

  bool isFirst = true;
  int dw, dh, x = 0, y = 0;
  int xMin, yMin, xMax, yMax;

  for (dbBox* box : bpin->getBoxes()) {
    dw = defdist(int(box->getDX() / 2));
    dh = defdist(int(box->getDY() / 2));

    if (isFirst) {
      isFirst = false;
      x = defdist(box->xMin()) + dw;
      y = defdist(box->yMin()) + dh;
    }

    xMin = defdist(box->xMin()) - x;
    yMin = defdist(box->yMin()) - y;
    xMax = defdist(box->xMax()) - x;
    yMax = defdist(box->yMax()) - y;
    dbTechLayer* layer = box->getTechLayer();
    std::string lname = layer->getName();

    *_out << "\n       ";
    if (_version == DefOut::DEF_5_5) {
      *_out << " + LAYER " << lname << " ( " << xMin << " " << yMin << " ) ( "
            << xMax << " " << yMax << " )";
    } else {
      if (_version == DefOut::DEF_5_8) {
        uint32_t mask = box->getLayerMask();
        if (mask != 0) {
          // add mask information to layer name
          lname += " MASK " + std::to_string(mask);
        }
      }
      if (bpin->hasEffectiveWidth()) {
        int w = defdist(bpin->getEffectiveWidth());
        *_out << " + LAYER " << lname << " DESIGNRULEWIDTH " << w << " ( "
              << xMin << " " << yMin << " ) ( " << xMax << " " << yMax << " )";
      } else if (bpin->hasMinSpacing()) {
        int s = defdist(bpin->getMinSpacing());
        *_out << " + LAYER " << lname << " SPACING " << s << " ( " << xMin
              << " " << yMin << " ) ( " << xMax << " " << yMax << " )";
      } else {
        *_out << " + LAYER " << lname << " ( " << xMin << " " << yMin << " ) ( "
              << xMax << " " << yMax << " )";
      }
    }
  }

  dbPlacementStatus status = bpin->getPlacementStatus();

  switch (status.getValue()) {
    case dbPlacementStatus::NONE:
    case dbPlacementStatus::UNPLACED:
      break;

    case dbPlacementStatus::SUGGESTED:
    case dbPlacementStatus::PLACED: {
      *_out << "\n        + PLACED ( " << x << " " << y << " ) N";
      break;
    }

    case dbPlacementStatus::LOCKED:
    case dbPlacementStatus::FIRM: {
      *_out << "\n        + FIXED ( " << x << " " << y << " ) N";
      break;
    }

    case dbPlacementStatus::COVER: {
      *_out << "\n        + COVER ( " << x << " " << y << " ) N";
      break;
    }
  }
}

void DefOut::Impl::writeBlockages(dbBlock* block)
{
  dbSet<dbObstruction> obstructions_raw = block->getObstructions();
  dbSet<dbBlockage> blockages_raw = block->getBlockages();

  std::vector<dbObstruction*> obstructions;
  std::vector<dbBlockage*> blockages;

  for (const auto& obstruction : obstructions_raw) {
    if (obstruction->isSystemReserved()) {
      continue;
    }
    obstructions.push_back(obstruction);
  }

  for (const auto& blockage : blockages_raw) {
    if (blockage->isSystemReserved()) {
      continue;
    }
    blockages.push_back(blockage);
  }

  int bcnt = obstructions.size() + blockages.size();

  if (bcnt == 0) {
    return;
  }

  bool first = true;

  std::vector<dbObstruction*> sorted_obs(obstructions.begin(),
                                         obstructions.end());
  std::ranges::sort(sorted_obs, [](dbObstruction* a, dbObstruction* b) {
    dbBox* bbox_a = a->getBBox();
    dbTechLayer* layer_a = bbox_a->getTechLayer();

    dbBox* bbox_b = b->getBBox();
    dbTechLayer* layer_b = bbox_a->getTechLayer();
    if (layer_a != layer_b) {
      return layer_a->getNumber() < layer_b->getNumber();
    }

    Rect rect_a = bbox_a->getBox();
    Rect rect_b = bbox_b->getBox();
    return rect_a < rect_b;
  });
  for (dbObstruction* obs : sorted_obs) {
    dbInst* inst = obs->getInstance();
    if (inst && _select_inst_map && !(*_select_inst_map)[inst]) {
      continue;
    }

    if (first) {
      first = false;
      *_out << "BLOCKAGES " << bcnt << " ;\n";
    }

    dbBox* bbox = obs->getBBox();
    dbTechLayer* layer = bbox->getTechLayer();

    *_out << "    - LAYER " << layer->getName();

    if (inst) {
      std::string iname = inst->getName();
      *_out << " + COMPONENT " << iname;
    }

    if (obs->isSlotObstruction()) {
      *_out << " + SLOTS";
    }

    if (obs->isFillObstruction()) {
      *_out << " + FILLS";
    }

    if (obs->isPushedDown()) {
      *_out << " + PUSHDOWN";
    }

    if (_version >= DefOut::DEF_5_6) {
      if (obs->hasEffectiveWidth()) {
        int w = defdist(obs->getEffectiveWidth());
        *_out << " + DESIGNRULEWIDTH " << w;
      } else if (obs->hasMinSpacing()) {
        int s = defdist(obs->getMinSpacing());
        *_out << " + SPACING " << s;
      }
    }

    int x1 = defdist(bbox->xMin());
    int y1 = defdist(bbox->yMin());
    int x2 = defdist(bbox->xMax());
    int y2 = defdist(bbox->yMax());

    *_out << " RECT ( " << x1 << " " << y1 << " ) ( " << x2 << " " << y2
          << " ) ;\n";
  }

  std::vector<dbBlockage*> sorted_blockages(blockages.begin(), blockages.end());
  std::ranges::sort(sorted_blockages, [](dbBlockage* a, dbBlockage* b) {
    dbBox* bbox_a = a->getBBox();
    dbBox* bbox_b = b->getBBox();
    Rect rect_a = bbox_a->getBox();
    Rect rect_b = bbox_b->getBox();
    return rect_a < rect_b;
  });

  for (dbBlockage* blk : sorted_blockages) {
    dbInst* inst = blk->getInstance();
    if (inst && _select_inst_map && !(*_select_inst_map)[inst]) {
      continue;
    }

    if (first) {
      first = false;
      *_out << "BLOCKAGES " << bcnt << " ;\n";
    }

    *_out << "    - PLACEMENT";

    if (blk->isSoft()) {
      *_out << " + SOFT";
    }

    if (blk->getMaxDensity() > 0) {
      *_out << " + PARTIAL " << fmt::format("{:f}", blk->getMaxDensity());
    }

    if (inst) {
      std::string iname = inst->getName();
      *_out << " + COMPONENT " << iname;
    }

    if (blk->isPushedDown()) {
      *_out << " + PUSHDOWN";
    }

    dbBox* bbox = blk->getBBox();
    int x1 = defdist(bbox->xMin());
    int y1 = defdist(bbox->yMin());
    int x2 = defdist(bbox->xMax());
    int y2 = defdist(bbox->yMax());

    *_out << " RECT ( " << x1 << " " << y1 << " ) ( " << x2 << " " << y2
          << " ) ;\n";
  }

  if (!first) {
    *_out << "END BLOCKAGES\n";
  }
}

void DefOut::Impl::formatFill(dbFill* fill, std::string& out) const
{
  out.append("    - LAYER ");
  out.append(fill->getTechLayer()->getConstName());

  uint32_t mask = fill->maskNumber();
  if (mask != 0) {
    out.append(" + MASK ");
    appendUInt(out, mask);
  }

  if (fill->needsOPC()) {
    out.append(" + OPC");
  }

  Rect r;
  fill->getRect(r);

  int x1 = defdist(r.xMin());
  int y1 = defdist(r.yMin());
  int x2 = defdist(r.xMax());
  int y2 = defdist(r.yMax());

  out.append(" RECT ( ");
  appendInt(out, x1);
  out.push_back(' ');
  appendInt(out, y1);
  out.append(" ) ( ");
  appendInt(out, x2);
  out.push_back(' ');
  appendInt(out, y2);
  out.append(" ) ;\n");
}

void DefOut::Impl::writeFills(dbBlock* block)
{
  dbSet<dbFill> fills = block->getFills();
  int num_fills = fills.size();

  if (num_fills == 0) {
    return;
  }

  *_out << "FILLS " << num_fills << " ;\n";

  std::vector<dbFill*> fill_vec;
  fill_vec.reserve(num_fills);
  for (dbFill* fill : fills) {
    fill_vec.push_back(fill);
  }

  writeFormattedChunks(
      *_out, fill_vec, 64, [this](dbFill* fill, std::string& buf) {
        formatFill(fill, buf);
      });

  *_out << "END FILLS\n";
}

void DefOut::Impl::writeNets(dbBlock* block)
{
  dbSet<dbNet> nets = block->getNets();

  auto sorted_nets = sortedSet(nets);

  std::vector<dbNet*> special_nets;
  std::vector<dbNet*> regular_nets;
  regular_nets.reserve(sorted_nets.size());

  for (dbNet* net : sorted_nets) {
    if (_select_net_map) {
      if (!(*_select_net_map)[net]) {
        continue;
      }
    }

    if (!net->isSpecial()) {
      regular_nets.push_back(net);
    } else {
      special_nets.push_back(net);

      // Check for non-special iterms.
      for (dbITerm* iterm : net->getITerms()) {
        if (!iterm->isSpecial()) {
          regular_nets.push_back(net);
          break;
        }
      }
    }
  }

  if (!special_nets.empty()) {
    // Track whether each mterm name is connected to a single unique net across
    // all instances (needed to decide wildcard "* <mterm>" emission).
    struct NetTracker
    {
      dbNet* first_net{nullptr};
      uint8_t count{0};
    };
    std::unordered_map<std::string_view, NetTracker> mterm_nets;
    for (auto* inst : block->getInsts()) {
      for (auto* iterm : inst->getITerms()) {
        const std::string_view mname = iterm->getMTerm()->getConstName();
        NetTracker& tracker = mterm_nets[mname];
        dbNet* inet = iterm->getNet();
        if (tracker.count == 0) {
          tracker.first_net = inet;
          tracker.count = 1;
        } else if (tracker.count == 1 && tracker.first_net != inet) {
          tracker.count = 2;
        }
      }
    }

    std::unordered_set<std::string_view> wildcard_mterms;
    for (const auto& [mname, tracker] : mterm_nets) {
      if (tracker.count == 1) {
        wildcard_mterms.insert(mname);
      }
    }

    *_out << "SPECIALNETS " << special_nets.size() << " ;\n";

    for (dbNet* net : special_nets) {
      writeSNet(net, wildcard_mterms);
    }

    *_out << "END SPECIALNETS\n";
  }

  *_out << "NETS " << regular_nets.size() << " ;\n";

  writeFormattedChunks(
      *_out, regular_nets, 256, [this](dbNet* net, std::string& buf) {
        formatNet(net, buf);
      });

  *_out << "END NETS\n";
}

void DefOut::Impl::writeSNet(
    dbNet* net,
    const std::unordered_set<std::string_view>& wildcard_mterms)
{
  *_out << "    - " << net->getConstName();

  int i = 0;

  for (dbBTerm* bterm : net->getBTerms()) {
    if ((++i & 7) == 0) {
      *_out << "\n    ";
    }
    *_out << " ( PIN " << bterm->getConstName() << " )";
  }

  char ttname[max_name_length];
  std::set<std::string> wild_names;
  for (dbITerm* iterm : net->getITerms()) {
    if (!iterm->isSpecial()) {
      continue;
    }

    dbInst* inst = iterm->getInst();
    dbMTerm* mterm = iterm->getMTerm();
    char* mtname = mterm->getName(inst, &ttname[0]);
    bool iswildcard = wildcard_mterms.contains(mterm->getConstName());
    if (iswildcard) {
      if (wild_names.find(mtname) == wild_names.end()) {
        *_out << " ( * " << mtname << " )";
        ++i;
        wild_names.insert(mtname);
      }
    } else {
      if ((++i & 7) == 0) {
        *_out << "\n      ( " << inst->getConstName() << " " << mtname << " )";
      } else {
        *_out << " ( " << inst->getConstName() << " " << mtname << " )";
      }
    }
  }

  const char* sig_type = defSigType(net->getSigType());
  *_out << " + USE " << sig_type;

  for (dbSWire* swire : net->getSWires()) {
    writeSWire(swire);
  }

  dbSourceType source = net->getSourceType();

  switch (source.getValue()) {
    case dbSourceType::NONE:
      break;

    case dbSourceType::NETLIST:
      *_out << " + SOURCE NETLIST";
      break;

    case dbSourceType::DIST:
      *_out << " + SOURCE DIST";
      break;

    case dbSourceType::USER:
      *_out << " + SOURCE USER";
      break;

    case dbSourceType::TIMING:
      *_out << " + SOURCE TIMING";
      break;

    case dbSourceType::TEST:
      break;
  }

  if (net->hasFixedBump()) {
    *_out << " + FIXEDBUMP";
  }

  if (net->getWeight() != 1) {
    *_out << " + WEIGHT " << net->getWeight();
  }

  if (hasProperties(net, SPECIALNET)) {
    *_out << " + PROPERTY ";
    writeProperties(net);
  }

  *_out << " ;\n";
}

void DefOut::Impl::formatWire(dbWire* wire,
                              dbTechNonDefaultRule* non_default_rule,
                              std::string& out) const
{
  dbWireDecoder decode;
  dbTechLayer* layer;
  dbWireType prev_wire_type = dbWireType::NONE;
  int point_cnt = 0;
  int path_cnt = 0;
  int prev_x = std::numeric_limits<int>::max();
  int prev_y = std::numeric_limits<int>::max();
  int prev_junction_id = -1;
  bool virtual_point = false;

  for (decode.begin(wire);;) {
    dbWireDecoder::OpCode opcode = decode.next();
    std::optional<uint8_t> color = decode.getColor();
    std::optional<dbWireDecoder::ViaColor> viacolor = decode.getViaColor();

    switch (opcode) {
      case dbWireDecoder::PATH:
      case dbWireDecoder::SHORT:
      case dbWireDecoder::VWIRE:
      case dbWireDecoder::JUNCTION: {
        if (opcode == dbWireDecoder::VWIRE
            && decode.getJunctionValue() == prev_junction_id) {
          virtual_point = true;
          break;
        }

        layer = decode.getLayer();
        const char* lname = layer->getConstName();

        dbWireType wire_type = decode.getWireType();
        if (wire->getNet()->getWireType() == dbWireType::FIXED) {
          wire_type = dbWireType::FIXED;
        }

        if ((path_cnt == 0) || (wire_type != prev_wire_type)) {
          out.append("\n      + ");
          out.append(wire_type.getString());
          out.push_back(' ');
          out.append(lname);
        } else {
          out.append("\n      NEW ");
          out.append(lname);
        }

        if (non_default_rule && (decode.peek() != dbWireDecoder::RULE)) {
          out.append(" TAPER");
        }

        prev_wire_type = wire_type;
        point_cnt = 0;
        prev_junction_id = -1;
        virtual_point = false;
        ++path_cnt;
        break;
      }

      case dbWireDecoder::POINT: {
        int x, y;
        decode.getPoint(x, y);
        x = defdist(x);
        y = defdist(y);

        if ((++point_cnt & 7) == 0) {
          out.append("\n    ");
        }

        if (virtual_point) {
          out.append(" VIRTUAL ( ");
          appendInt(out, x);
          out.push_back(' ');
          appendInt(out, y);
          out.append(" )");
          virtual_point = false;
          prev_x = x;
          prev_y = y;
          prev_junction_id = decode.getJunctionId();
          break;
        }

        if (point_cnt == 1) {
          out.append(" ( ");
          appendInt(out, x);
          out.push_back(' ');
          appendInt(out, y);
          out.append(" )");
        } else if (x == prev_x) {
          if (point_cnt % 2 == 0 && color) {
            out.append("MASK ");
            appendUInt(out, color.value());
          }
          out.append(" ( * ");
          appendInt(out, y);
          out.append(" )");
        } else if (y == prev_y) {
          if (point_cnt % 2 == 0 && color) {
            out.append("MASK ");
            appendUInt(out, color.value());
          }
          out.append(" ( ");
          appendInt(out, x);
          out.append(" * )");
        }

        prev_x = x;
        prev_y = y;
        prev_junction_id = decode.getJunctionId();
        break;
      }

      case dbWireDecoder::POINT_EXT: {
        int x, y, ext;
        decode.getPoint(x, y, ext);
        x = defdist(x);
        y = defdist(y);
        ext = defdist(ext);

        if ((++point_cnt & 7) == 0) {
          out.append("\n    ");
        }

        if (virtual_point) {
          out.append(" VIRTUAL ( ");
          appendInt(out, x);
          out.push_back(' ');
          appendInt(out, y);
          out.append(" )");
          virtual_point = false;
          prev_x = x;
          prev_y = y;
          prev_junction_id = decode.getJunctionId();
          break;
        }

        if (point_cnt == 1) {
          out.append(" ( ");
          appendInt(out, x);
          out.push_back(' ');
          appendInt(out, y);
          out.push_back(' ');
          appendInt(out, ext);
          out.append(" )");
        } else if ((x == prev_x) && (y == prev_y)) {
          out.append(" ( * * ");
          appendInt(out, ext);
          out.append(" )");
        } else if (x == prev_x) {
          out.append(" ( * ");
          appendInt(out, y);
          out.push_back(' ');
          appendInt(out, ext);
          out.append(" )");
        } else if (y == prev_y) {
          out.append(" ( ");
          appendInt(out, x);
          out.append(" * ");
          appendInt(out, ext);
          out.append(" )");
        }

        prev_x = x;
        prev_y = y;
        prev_junction_id = decode.getJunctionId();
        break;
      }

      case dbWireDecoder::VIA: {
        if ((++point_cnt & 7) == 0) {
          out.append("\n    ");
        }

        dbVia* via = decode.getVia();

        out.push_back(' ');
        if ((_version >= DefOut::DEF_5_8) && viacolor) {
          out.append("MASK ");
          appendUInt(out, viacolor.value().top_color);
          appendUInt(out, viacolor.value().cut_color);
          appendUInt(out, viacolor.value().bottom_color);
          out.push_back(' ');
        }

        if ((_version >= DefOut::DEF_5_6) && via->isViaRotated()) {
          const char* vname = via->getTechVia()
                                  ? via->getTechVia()->getConstName()
                                  : via->getBlockVia()->getConstName();
          out.append(vname);
          out.push_back(' ');
          out.append(defOrient(via->getOrient()));
        } else {
          out.append(via->getConstName());
        }
        break;
      }

      case dbWireDecoder::TECH_VIA: {
        if ((++point_cnt & 7) == 0) {
          out.append("\n    ");
        }

        out.push_back(' ');
        if ((_version >= DefOut::DEF_5_8) && viacolor) {
          out.append("MASK ");
          appendUInt(out, viacolor.value().top_color);
          appendUInt(out, viacolor.value().cut_color);
          appendUInt(out, viacolor.value().bottom_color);
          out.push_back(' ');
        }

        dbTechVia* via = decode.getTechVia();
        out.append(via->getConstName());
        break;
      }

      case dbWireDecoder::ITERM:
      case dbWireDecoder::BTERM:
        break;

      case dbWireDecoder::RULE: {
        if (point_cnt == 0) {
          dbTechLayerRule* rule = decode.getRule();
          dbTechNonDefaultRule* taper_rule = rule->getNonDefaultRule();

          if (non_default_rule == nullptr || non_default_rule != taper_rule) {
            out.append(" TAPERRULE ");
            out.append(taper_rule->getConstName());
            out.push_back(' ');
          }
        }
        break;
      }

      case dbWireDecoder::RECT: {
        if ((++point_cnt & 7) == 0) {
          out.append("\n    ");
        }

        int deltaX1;
        int deltaY1;
        int deltaX2;
        int deltaY2;
        decode.getRect(deltaX1, deltaY1, deltaX2, deltaY2);
        deltaX1 = defdist(deltaX1);
        deltaY1 = defdist(deltaY1);
        deltaX2 = defdist(deltaX2);
        deltaY2 = defdist(deltaY2);
        if (color.has_value()) {
          out.append(" RECT MASK ");
          out.push_back(static_cast<char>(color.value()));
          out.append(" ( ");
        } else {
          out.append(" RECT ( ");
        }
        appendInt(out, deltaX1);
        out.push_back(' ');
        appendInt(out, deltaY1);
        out.push_back(' ');
        appendInt(out, deltaX2);
        out.push_back(' ');
        appendInt(out, deltaY2);
        out.append(" ) ");
        break;
      }

      case dbWireDecoder::END_DECODE:
        return;
    }
  }
}

void DefOut::Impl::writeSWire(dbSWire* wire)
{
  switch (wire->getWireType().getValue()) {
    case dbWireType::COVER:
      *_out << "\n      + COVER";
      break;

    case dbWireType::FIXED:
      *_out << "\n      + FIXED";
      break;

    case dbWireType::ROUTED:
      *_out << "\n      + ROUTED";
      break;

    case dbWireType::SHIELD: {
      dbNet* s = wire->getShield();
      if (s) {
        std::string n = s->getName();
        *_out << "\n      + SHIELD " << n;
      } else {
        _logger->warn(utl::ODB, 174, "warning: missing shield net");
        *_out << "\n      + ROUTED";
      }
      break;
    }

    default:
      *_out << "\n      + ROUTED";
      break;
  }

  int i = 0;

  for (dbSBox* box : wire->getWires()) {
    if (i++ > 0) {
      *_out << "\n      NEW";
    }

    if (!box->isVia()) {
      writeSpecialPath(box);

    } else if (box->getTechVia()) {
      dbWireShapeType type = box->getWireShapeType();
      dbTechVia* v = box->getTechVia();
      std::string vn = v->getName();
      dbTechLayer* l = v->getBottomLayer();
      const std::string ln = l->getName();

      const Point pt = box->getViaXY();

      if (box->hasViaLayerMasks()) {
        vn = fmt::format("MASK {}{}{} {}",
                         box->getViaTopLayerMask(),
                         box->getViaCutLayerMask(),
                         box->getViaBottomLayerMask(),
                         vn);
      }

      if (type.getValue() == dbWireShapeType::NONE) {
        *_out << " " << ln << " 0 ( " << defdist(pt.getX()) << " "
              << defdist(pt.getY()) << " ) " << vn;
      } else {
        *_out << " " << ln << " 0 + SHAPE " << type.getString() << " ( "
              << defdist(pt.getX()) << " " << defdist(pt.getY()) << " ) " << vn;
      }
    } else if (box->getBlockVia()) {
      dbWireShapeType type = box->getWireShapeType();
      dbVia* v = box->getBlockVia();
      std::string vn = v->getName();
      dbTechLayer* l = v->getBottomLayer();
      const std::string ln = l->getName();

      const Point pt = box->getViaXY();

      if (box->hasViaLayerMasks()) {
        vn = fmt::format("MASK {}{}{} {}",
                         box->getViaTopLayerMask(),
                         box->getViaCutLayerMask(),
                         box->getViaBottomLayerMask(),
                         vn);
      }

      if (type.getValue() == dbWireShapeType::NONE) {
        *_out << " " << ln << " 0 ( " << defdist(pt.getX()) << " "
              << defdist(pt.getY()) << " ) " << vn;
      } else {
        *_out << " " << ln << " 0 + SHAPE " << type.getString() << " ( "
              << defdist(pt.getX()) << " " << defdist(pt.getY()) << " ) " << vn;
      }
    }
  }
}

void DefOut::Impl::writeSpecialPath(dbSBox* box)
{
  dbTechLayer* l = box->getTechLayer();
  const std::string ln = l->getName();

  int x1 = box->xMin();
  int y1 = box->yMin();
  int x2 = box->xMax();
  int y2 = box->yMax();
  uint32_t dx = x2 - x1;
  uint32_t dy = y2 - y1;
  uint32_t w;
  uint32_t mask = box->getLayerMask();

  switch (box->getDirection()) {
    case dbSBox::UNDEFINED: {
      bool dx_even = ((dx & 1) == 0);
      bool dy_even = ((dy & 1) == 0);

      if (dx_even && dy_even) {
        if (dy < dx) {
          w = dy;
          uint32_t dw = dy >> 1;
          y1 += dw;
          y2 -= dw;
          assert(y1 == y2);
        } else {
          w = dx;
          uint32_t dw = dx >> 1;
          x1 += dw;
          x2 -= dw;
          assert(x1 == x2);
        }
      } else if (dx_even) {
        w = dx;
        uint32_t dw = dx >> 1;
        x1 += dw;
        x2 -= dw;
        assert(x1 == x2);
      } else if (dy_even) {
        w = dy;
        uint32_t dw = dy >> 1;
        y1 += dw;
        y2 -= dw;
        assert(y1 == y2);
      } else {
        throw std::runtime_error("odd dimension in both directions");
      }

      break;
    }

    case dbSBox::HORIZONTAL: {
      w = dy;
      uint32_t dw = dy >> 1;
      y1 += dw;
      y2 -= dw;
      assert(y1 == y2);
      break;
    }

    case dbSBox::VERTICAL: {
      w = dx;
      uint32_t dw = dx >> 1;
      x1 += dw;
      x2 -= dw;
      assert(x1 == x2);
      break;
    }
    case dbSBox::OCTILINEAR: {
      Oct oct = box->getOct();
      x1 = oct.getCenterLow().getX();
      y1 = oct.getCenterLow().getY();
      x2 = oct.getCenterHigh().getX();
      y2 = oct.getCenterHigh().getY();
      w = oct.getWidth();
      break;
    }
    default:
      throw std::runtime_error("unknown direction");
      break;
  }

  dbWireShapeType type = box->getWireShapeType();

  *_out << " " << ln << " " << defdist(w);
  if (type.getValue() != dbWireShapeType::NONE) {
    *_out << " + SHAPE " << type.getString();
  }
  *_out << " ( " << defdist(x1) << " " << defdist(y1) << " )";
  if (mask != 0) {
    *_out << " MASK " << mask;
  }
  *_out << " ( " << defdist(x2) << " " << defdist(y2) << " )";
}

void DefOut::Impl::formatNet(dbNet* net, std::string& out) const
{
  out.append("    - ");
  out.append(net->getConstName());

  char ttname[max_name_length];
  int i = 0;

  for (dbBTerm* bterm : net->getBTerms()) {
    const char* pin_name = bterm->getConstName();
    if ((++i & 7) == 0) {
      out.append("\n     ");
    }
    out.append(" ( PIN ");
    out.append(pin_name);
    out.append(" )");
  }

  for (dbITerm* iterm : net->getITerms()) {
    if (iterm->isSpecial()) {
      continue;
    }

    dbInst* inst = iterm->getInst();
    if (_select_inst_map && !(*_select_inst_map)[inst]) {
      continue;  // for power nets in regular net section, tie-lo/hi
    }
    dbMTerm* mterm = iterm->getMTerm();
    char* mtname = mterm->getName(inst, &ttname[0]);

    if ((++i & 7) == 0) {
      out.append("\n     ");
    }

    out.append(" ( ");
    out.append(inst->getConstName());
    out.push_back(' ');
    out.append(mtname);
    out.append(" )");
  }

  if (net->getXTalkClass() != 0) {
    out.append(" + XTALK ");
    appendInt(out, net->getXTalkClass());
  }

  const char* sig_type = defSigType(net->getSigType());
  out.append(" + USE ");
  out.append(sig_type);

  dbTechNonDefaultRule* non_default_rule = net->getNonDefaultRule();

  if (non_default_rule) {
    out.append(" + NONDEFAULTRULE ");
    out.append(non_default_rule->getConstName());
  }

  dbWire* wire = net->getWire();

  if (wire) {
    formatWire(wire, non_default_rule, out);
  }

  dbSourceType source = net->getSourceType();

  switch (source.getValue()) {
    case dbSourceType::NONE:
      break;

    case dbSourceType::NETLIST:
      out.append(" + SOURCE NETLIST");
      break;

    case dbSourceType::DIST:
      out.append(" + SOURCE DIST");
      break;

    case dbSourceType::USER:
      out.append(" + SOURCE USER");
      break;

    case dbSourceType::TIMING:
      out.append(" + SOURCE TIMING");
      break;

    case dbSourceType::TEST:
      out.append(" + SOURCE TEST");
      break;
  }

  if (net->hasFixedBump()) {
    out.append(" + FIXEDBUMP");
  }

  if (net->getWeight() != 1) {
    out.append(" + WEIGHT ");
    appendInt(out, net->getWeight());
  }

  if (hasProperties(net, NET)) {
    out.append(" + PROPERTY ");
    formatProperties(net, out);
  }

  out.append(" ;\n");
}

//
// See defin/definProDefs.h
//
void DefOut::Impl::writePropertyDefinitions(dbBlock* block)
{
  dbProperty* defs
      = dbProperty::find(block, "__ADS_DEF_PROPERTY_DEFINITIONS__");

  if (defs == nullptr) {
    return;
  }

  *_out << "PROPERTYDEFINITIONS\n";

  for (dbProperty* obj : dbProperty::getProperties(defs)) {
    std::string objType = obj->getName();

    ObjType obj_type;

    if (strcmp(objType.c_str(), "COMPONENT") == 0) {
      obj_type = COMPONENT;
    } else if (strcmp(objType.c_str(), "COMPONENTPIN") == 0) {
      obj_type = COMPONENTPIN;
    } else if (strcmp(objType.c_str(), "DESIGN") == 0) {
      obj_type = DESIGN;
    } else if (strcmp(objType.c_str(), "GROUP") == 0) {
      obj_type = GROUP;
    } else if (strcmp(objType.c_str(), "NET") == 0) {
      obj_type = NET;
    } else if (strcmp(objType.c_str(), "NONDEFAULTRULE") == 0) {
      obj_type = NONDEFAULTRULE;
    } else if (strcmp(objType.c_str(), "REGION") == 0) {
      obj_type = REGION;
    } else if (strcmp(objType.c_str(), "ROW") == 0) {
      obj_type = ROW;
    } else if (strcmp(objType.c_str(), "SPECIALNET") == 0) {
      obj_type = SPECIALNET;
    } else {
      continue;
    }

    std::map<std::string, bool>& defs_map = _prop_defs[obj_type];

    for (dbProperty* prop : dbProperty::getProperties(obj)) {
      std::string name = prop->getName();
      defs_map[std::string(name)] = true;
      switch (prop->getType()) {
        case dbProperty::STRING_PROP:
          *_out << objType << " " << name << " STRING ";
          break;

        case dbProperty::INT_PROP:
          *_out << objType << " " << name << " INTEGER ";
          break;

        case dbProperty::DOUBLE_PROP:
          *_out << objType << " " << name << " REAL ";
          break;

        default:
          continue;
      }

      dbProperty* minV = dbProperty::find(prop, "MIN");
      dbProperty* maxV = dbProperty::find(prop, "MAX");

      if (minV && maxV) {
        *_out << "RANGE ";
        writePropValue(minV);
        writePropValue(maxV);
      }

      dbProperty* value = dbProperty::find(prop, "VALUE");

      if (value) {
        writePropValue(value);
      }

      *_out << ";\n";
    }
  }

  *_out << "END PROPERTYDEFINITIONS\n";
}

void DefOut::Impl::formatPropValue(dbProperty* prop, std::string& out) const
{
  switch (prop->getType()) {
    case dbProperty::STRING_PROP: {
      dbStringProperty* p = (dbStringProperty*) prop;
      out.push_back('"');
      out.append(p->getValue());
      out.append("\" ");
      break;
    }

    case dbProperty::INT_PROP: {
      dbIntProperty* p = (dbIntProperty*) prop;
      appendInt(out, p->getValue());
      out.push_back(' ');
      break;
    }

    case dbProperty::DOUBLE_PROP: {
      dbDoubleProperty* p = (dbDoubleProperty*) prop;
      double v = p->getValue();
      out.append(fmt::format("{:g} ", v));
      break;
    }

    default:
      break;
  }
}

void DefOut::Impl::formatProperties(dbObject* object, std::string& out) const
{
  int cnt = 0;

  for (dbProperty* prop : dbProperty::getProperties(object)) {
    if (cnt && ((cnt & 3) == 0)) {
      out.append("\n    ");
    }

    out.append(prop->getName());
    out.push_back(' ');
    formatPropValue(prop, out);
    ++cnt;
  }
}

void DefOut::Impl::writePropValue(dbProperty* prop)
{
  switch (prop->getType()) {
    case dbProperty::STRING_PROP: {
      dbStringProperty* p = (dbStringProperty*) prop;
      std::string v = p->getValue();
      *_out << "\"" << v << "\" ";
      break;
    }

    case dbProperty::INT_PROP: {
      dbIntProperty* p = (dbIntProperty*) prop;
      int v = p->getValue();
      *_out << v << " ";
      break;
    }

    case dbProperty::DOUBLE_PROP: {
      dbDoubleProperty* p = (dbDoubleProperty*) prop;
      double v = p->getValue();
      *_out << fmt::format("{:g} ", v);
      break;
    }

    default:
      break;
  }
}

void DefOut::Impl::writeProperties(dbObject* object)
{
  int cnt = 0;

  for (dbProperty* prop : dbProperty::getProperties(object)) {
    if (cnt && ((cnt & 3) == 0)) {
      *_out << "\n    ";
    }

    std::string name = prop->getName();
    *_out << name << " ";
    writePropValue(prop);
    ++cnt;
  }
}

bool DefOut::Impl::hasProperties(dbObject* object, ObjType type) const
{
  if (_prop_defs[type].empty()) {
    return false;
  }
  for (dbProperty* prop : dbProperty::getProperties(object)) {
    std::string name = prop->getName();

    if (_prop_defs[type].find(name) != _prop_defs[type].end()) {
      return true;
    }
  }

  return false;
}

void DefOut::Impl::writePinProperties(dbBlock* block)
{
  uint32_t cnt = 0;

  dbSet<dbBTerm> bterms = block->getBTerms();

  for (dbBTerm* bterm : bterms) {
    if (hasProperties(bterm, COMPONENTPIN)) {
      ++cnt;
    }
  }

  dbSet<dbITerm> iterms = block->getITerms();

  for (dbITerm* iterm : iterms) {
    if (hasProperties(iterm, COMPONENTPIN)) {
      ++cnt;
    }
  }

  if (cnt == 0) {
    return;
  }

  *_out << "PINPROPERTIES " << cnt << " ;\n";

  for (dbBTerm* bterm : bterms) {
    if (hasProperties(bterm, COMPONENTPIN)) {
      std::string name = bterm->getName();
      *_out << "  - PIN " << name << " + PROPERTY ";
      writeProperties(bterm);
      *_out << " ;\n";
    }
  }

  char ttname[max_name_length];
  for (dbITerm* iterm : iterms) {
    if (hasProperties(iterm, COMPONENTPIN)) {
      dbInst* inst = iterm->getInst();
      dbMTerm* mterm = iterm->getMTerm();
      std::string iname = inst->getName();
      // std::string mtname = mterm->getName();
      char* mtname = mterm->getName(inst, &ttname[0]);
      *_out << "  - " << iname << " " << mtname << " + PROPERTY ";
      writeProperties(iterm);
      *_out << " ;\n";
    }
  }

  *_out << "END PINPROPERTIES\n";
}

}  // namespace odb
