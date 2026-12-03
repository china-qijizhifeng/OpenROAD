// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2019-2025, The OpenROAD Authors

#include "odb/gdsout.h"

#if defined(__APPLE__)
#include <machine/endian.h>
#else
#include <endian.h>
#endif

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

#include "odb/db.h"
#include "odb/dbTypes.h"
#include "odb/gdsUtil.h"
#include "odb/geom.h"
#include "utl/Logger.h"

namespace odb::gds {

using utl::ODB;

namespace {
constexpr size_t kBufferCapacity = 1U << 20;  // 1 MiB write buffer
}  // namespace

GDSWriter::GDSWriter(utl::Logger* logger) : logger_(logger)
{
}

void GDSWriter::flushBuffer()
{
  if (!out_buf_.empty()) {
    file_.write(out_buf_.data(), static_cast<std::streamsize>(out_buf_.size()));
    out_buf_.clear();
  }
}

void GDSWriter::writeBytes(const void* data, size_t len)
{
  if (len == 0) {
    return;
  }
  if (out_buf_.size() + len > kBufferCapacity) {
    flushBuffer();
    if (len >= kBufferCapacity) {
      file_.write(static_cast<const char*>(data),
                  static_cast<std::streamsize>(len));
      return;
    }
  }
  const auto* bytes = static_cast<const char*>(data);
  out_buf_.insert(out_buf_.end(), bytes, bytes + len);
}

void GDSWriter::writeRecordHeader(uint16_t length,
                                  RecordType type,
                                  DataType data_type)
{
  char hdr[4];
  const uint16_t be_len = htobe16(length);
  std::memcpy(hdr, &be_len, sizeof(be_len));
  hdr[2] = static_cast<char>(fromRecordType(type));
  hdr[3] = static_cast<char>(fromDataType(data_type));
  writeBytes(hdr, sizeof(hdr));
}

void GDSWriter::writeNoDataRecord(RecordType type)
{
  writeRecordHeader(4, type, DataType::kNoData);
}

void GDSWriter::writeInt16Record(RecordType type, int16_t value)
{
  char buf[6];
  const uint16_t be_len = htobe16(6);
  const uint16_t be_val = htobe16(static_cast<uint16_t>(value));
  std::memcpy(buf, &be_len, 2);
  buf[2] = static_cast<char>(fromRecordType(type));
  buf[3] = static_cast<char>(fromDataType(DataType::kInt2));
  std::memcpy(buf + 4, &be_val, 2);
  writeBytes(buf, sizeof(buf));
}

void GDSWriter::writeInt32Record(RecordType type, int32_t value)
{
  char buf[8];
  const uint16_t be_len = htobe16(8);
  const uint32_t be_val = htobe32(static_cast<uint32_t>(value));
  std::memcpy(buf, &be_len, 2);
  buf[2] = static_cast<char>(fromRecordType(type));
  buf[3] = static_cast<char>(fromDataType(DataType::kInt4));
  std::memcpy(buf + 4, &be_val, 4);
  writeBytes(buf, sizeof(buf));
}

void GDSWriter::writeReal8Record(RecordType type, double value)
{
  char buf[12];
  const uint16_t be_len = htobe16(12);
  const uint64_t be_val = htobe64(double_to_real8(value));
  std::memcpy(buf, &be_len, 2);
  buf[2] = static_cast<char>(fromRecordType(type));
  buf[3] = static_cast<char>(fromDataType(DataType::kReal8));
  std::memcpy(buf + 4, &be_val, 8);
  writeBytes(buf, sizeof(buf));
}

void GDSWriter::writeStringRecord(RecordType type, std::string_view str)
{
  writeRecordHeader(
      static_cast<uint16_t>(4 + str.size()), type, DataType::kAsciiString);
  writeBytes(str.data(), str.size());
}

void GDSWriter::writeXYData(const Point* points, size_t count)
{
  const size_t total_bytes = 4 + count * 8;
  if (out_buf_.size() + total_bytes > kBufferCapacity) {
    flushBuffer();
  }
  writeRecordHeader(
      static_cast<uint16_t>(total_bytes), RecordType::XY, DataType::kInt4);
  for (size_t i = 0; i < count; ++i) {
    uint32_t xy[2] = {htobe32(static_cast<uint32_t>(points[i].x())),
                      htobe32(static_cast<uint32_t>(points[i].y()))};
    writeBytes(xy, sizeof(xy));
  }
}

void GDSWriter::write_gds(dbGDSLib* lib, const std::string& filename)
{
  lib_ = lib;
  out_buf_.clear();
  out_buf_.reserve(kBufferCapacity);
  file_.open(filename, std::ios::binary);
  if (!file_) {
    logger_->error(ODB, 447, "Could not open file {}", filename);
  }
  writeLib();
  flushBuffer();
  if (file_.is_open()) {
    file_.close();
  }
  lib_ = nullptr;
}

void GDSWriter::calcRecSize(record_t& r)
{
  r.length = 4;
  switch (r.dataType) {
    case DataType::kReal8:
      r.length += r.data64.size() * 8;
      break;
    case DataType::kInt4:
      r.length += r.data32.size() * 4;
      break;
    case DataType::kInt2:
      r.length += r.data16.size() * 2;
      break;
    case DataType::kAsciiString:
    case DataType::kBitArray:
      r.length += r.data8.size();
      break;
    case DataType::kNoData:
      break;
    case DataType::kReal4:
    case DataType::kInvalid:
      logger_->error(ODB, 448, "Invalid data type");
      break;
  }
}

void GDSWriter::writeReal8(double real)
{
  const uint64_t value = htobe64(double_to_real8(real));
  writeBytes(&value, sizeof(uint64_t));
}

void GDSWriter::writeInt32(int32_t i)
{
  const int32_t value = htobe32(i);
  writeBytes(&value, sizeof(int32_t));
}

void GDSWriter::writeInt16(int16_t i)
{
  const int16_t value = htobe16(i);
  writeBytes(&value, sizeof(int16_t));
}

void GDSWriter::writeInt8(int8_t i)
{
  writeBytes(&i, sizeof(int8_t));
}

void GDSWriter::writeRecord(record_t& r)
{
  calcRecSize(r);
  writeInt16(r.length);
  writeInt8(fromRecordType(r.type));
  writeInt8(fromDataType(r.dataType));

  switch (r.dataType) {
    case DataType::kReal8: {
      for (const auto& d : r.data64) {
        writeReal8(d);
      }
      break;
    }
    case DataType::kInt4: {
      for (const auto& d : r.data32) {
        writeInt32(d);
      }
      break;
    }
    case DataType::kInt2: {
      for (const auto& d : r.data16) {
        writeInt16(d);
      }
      break;
    }
    case DataType::kAsciiString:
    case DataType::kBitArray: {
      writeBytes(r.data8.c_str(), r.data8.size());
      break;
    }
    case DataType::kNoData: {
      break;
    }
    case DataType::kReal4:
    case DataType::kInvalid:
      logger_->error(ODB, 449, "Invalid data type");
      break;
  }
}

void GDSWriter::writeLib()
{
  record_t rh;
  rh.type = RecordType::HEADER;
  rh.dataType = DataType::kInt2;
  rh.data16 = {600};
  writeRecord(rh);

  record_t r;
  r.type = RecordType::BGNLIB;
  r.dataType = DataType::kInt2;

  const std::time_t now = std::time(nullptr);
  const std::tm* lt = std::localtime(&now);
  r.data16 = {(int16_t) lt->tm_year,
              (int16_t) lt->tm_mon,
              (int16_t) lt->tm_mday,
              (int16_t) lt->tm_hour,
              (int16_t) lt->tm_min,
              (int16_t) lt->tm_sec,
              (int16_t) lt->tm_year,
              (int16_t) lt->tm_mon,
              (int16_t) lt->tm_mday,
              (int16_t) lt->tm_hour,
              (int16_t) lt->tm_min,
              (int16_t) lt->tm_sec};
  writeRecord(r);

  record_t r2;
  r2.type = RecordType::LIBNAME;
  r2.dataType = DataType::kAsciiString;
  r2.data8 = lib_->getLibname();
  writeRecord(r2);

  record_t r3;

  r3.type = RecordType::UNITS;
  r3.dataType = DataType::kReal8;
  auto units = lib_->getUnits();
  r3.data64 = {units.first, units.second};
  writeRecord(r3);

  auto structures = lib_->getGDSStructures();
  for (auto s : structures) {
    writeStruct(s);
  }

  record_t r4;
  r4.type = RecordType::ENDLIB;
  r4.dataType = DataType::kNoData;
  writeRecord(r4);
}

void GDSWriter::writeStruct(dbGDSStructure* str)
{
  record_t r;
  r.type = RecordType::BGNSTR;
  r.dataType = DataType::kInt2;

  std::time_t now = std::time(nullptr);
  std::tm* lt = std::localtime(&now);
  r.data16 = {(int16_t) lt->tm_year,
              (int16_t) lt->tm_mon,
              (int16_t) lt->tm_mday,
              (int16_t) lt->tm_hour,
              (int16_t) lt->tm_min,
              (int16_t) lt->tm_sec,
              (int16_t) lt->tm_year,
              (int16_t) lt->tm_mon,
              (int16_t) lt->tm_mday,
              (int16_t) lt->tm_hour,
              (int16_t) lt->tm_min,
              (int16_t) lt->tm_sec};
  writeRecord(r);

  record_t r2;
  r2.type = RecordType::STRNAME;
  r2.dataType = DataType::kAsciiString;
  r2.data8 = str->getName();
  writeRecord(r2);

  for (auto boundary : str->getGDSBoundaries()) {
    writeBoundary(boundary);
  }

  for (auto box : str->getGDSBoxs()) {
    writeBox(box);
  }

  for (auto path : str->getGDSPaths()) {
    writePath(path);
  }

  for (auto sref : str->getGDSSRefs()) {
    writeSRef(sref);
  }

  for (auto aref : str->getGDSARefs()) {
    writeARef(aref);
  }

  for (auto text : str->getGDSTexts()) {
    writeText(text);
  }

  record_t r3;
  r3.type = RecordType::ENDSTR;
  r3.dataType = DataType::kNoData;
  writeRecord(r3);
}

template <typename T>
void GDSWriter::writePropAttr(T* el)
{
  const auto& props = el->getPropattr();
  for (const auto& pair : props) {
    writeInt16Record(RecordType::PROPATTR, pair.first);
    writeStringRecord(RecordType::PROPVALUE, pair.second);
  }
}

void GDSWriter::writeLayer(const int16_t layer)
{
  writeInt16Record(RecordType::LAYER, layer);
}

void GDSWriter::writeXY(const std::vector<Point>& points)
{
  writeXYData(points.data(), points.size());
}

void GDSWriter::writeDataType(const int16_t data_type)
{
  writeInt16Record(RecordType::DATATYPE, data_type);
}

void GDSWriter::writeEndel()
{
  writeNoDataRecord(RecordType::ENDEL);
}

void GDSWriter::writeBoundary(dbGDSBoundary* bnd)
{
  writeNoDataRecord(RecordType::BOUNDARY);

  writeLayer(bnd->getLayer());
  writeDataType(bnd->getDatatype());
  writeXY(bnd->getXY());

  writePropAttr(bnd);
  writeEndel();
}

void GDSWriter::writePath(dbGDSPath* path)
{
  writeNoDataRecord(RecordType::PATH);

  writeLayer(path->getLayer());
  writeDataType(path->getDatatype());

  if (path->getPathType() != 0) {
    writeInt16Record(RecordType::PATHTYPE, path->getPathType());
  }

  if (path->getWidth() != 0) {
    writeInt32Record(RecordType::WIDTH, path->getWidth());
  }

  writeXY(path->getXY());

  writePropAttr(path);
  writeEndel();
}

void GDSWriter::writeSRef(dbGDSSRef* sref)
{
  writeNoDataRecord(RecordType::SREF);

  writeStringRecord(RecordType::SNAME, sref->getStructure()->getName());

  if (!sref->getTransform().identity()) {
    writeSTrans(sref->getTransform());
  }

  const Point origin = sref->getOrigin();
  writeXYData(&origin, 1);

  writePropAttr(sref);
  writeEndel();
}

void GDSWriter::writeARef(dbGDSARef* aref)
{
  writeNoDataRecord(RecordType::AREF);

  writeStringRecord(RecordType::SNAME, aref->getStructure()->getName());

  if (!aref->getTransform().identity()) {
    writeSTrans(aref->getTransform());
  }

  const int16_t cols = aref->getNumColumns();
  const int16_t rows = aref->getNumRows();
  if (cols != 1 || rows != 1) {
    char buf[8];
    const uint16_t be_len = htobe16(8);
    const uint16_t be_cols = htobe16(static_cast<uint16_t>(cols));
    const uint16_t be_rows = htobe16(static_cast<uint16_t>(rows));
    std::memcpy(buf, &be_len, 2);
    buf[2] = static_cast<char>(fromRecordType(RecordType::COLROW));
    buf[3] = static_cast<char>(fromDataType(DataType::kInt2));
    std::memcpy(buf + 4, &be_cols, 2);
    std::memcpy(buf + 6, &be_rows, 2);
    writeBytes(buf, sizeof(buf));
  }

  const std::array<Point, 3> points
      = {aref->getOrigin(), aref->getLr(), aref->getUl()};
  writeXYData(points.data(), points.size());

  writePropAttr(aref);
  writeEndel();
}

void GDSWriter::writeText(dbGDSText* text)
{
  writeNoDataRecord(RecordType::TEXT);

  writeLayer(text->getLayer());
  writeInt16Record(RecordType::TEXTTYPE, text->getDatatype());

  writeTextPres(text->getPresentation());

  if (!text->getTransform().identity()) {
    writeSTrans(text->getTransform());
  }

  const Point origin = text->getOrigin();
  writeXYData(&origin, 1);

  writeStringRecord(RecordType::STRING, text->getText());

  writePropAttr(text);
  writeEndel();
}

void GDSWriter::writeBox(dbGDSBox* box)
{
  writeNoDataRecord(RecordType::BOX);

  writeLayer(box->getLayer());
  writeInt16Record(RecordType::BOXTYPE, box->getDatatype());

  const Rect b = box->getBounds();
  const std::array<Point, 5> points = {b.ll(), b.lr(), b.ur(), b.ul(), b.ll()};
  writeXYData(points.data(), points.size());

  writePropAttr(box);
  writeEndel();
}

void GDSWriter::writeSTrans(const dbGDSSTrans& strans)
{
  char buf[6];
  const uint16_t be_len = htobe16(6);
  std::memcpy(buf, &be_len, 2);
  buf[2] = static_cast<char>(fromRecordType(RecordType::STRANS));
  buf[3] = static_cast<char>(fromDataType(DataType::kBitArray));
  buf[4] = static_cast<char>(strans.flipX_ << 7);
  buf[5] = 0;
  writeBytes(buf, sizeof(buf));

  if (strans.mag_ != 1.0) {
    writeReal8Record(RecordType::MAG, strans.mag_);
  }

  if (strans.angle_ != 0.0) {
    writeReal8Record(RecordType::ANGLE, strans.angle_);
  }
}

void GDSWriter::writeTextPres(const dbGDSTextPres& pres)
{
  char buf[6];
  const uint16_t be_len = htobe16(6);
  std::memcpy(buf, &be_len, 2);
  buf[2] = static_cast<char>(fromRecordType(RecordType::PRESENTATION));
  buf[3] = static_cast<char>(fromDataType(DataType::kBitArray));
  buf[4] = 0;
  buf[5] = static_cast<char>((pres.v_pres_ << 2) | pres.h_pres_);
  writeBytes(buf, sizeof(buf));
}

}  // namespace odb::gds
