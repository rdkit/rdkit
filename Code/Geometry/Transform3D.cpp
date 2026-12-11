//
//   Copyright (C) 2003-2006 Rational Discovery LLC
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <RDGeneral/Invariant.h>
#include <cstring>
#include "Transform.h"
#include "Transform3D.h"
#include <cmath>
#include "point.h"

namespace RDGeom {
void Transform3D::setToIdentity() {
  double *data = d_data.get();
  memset(static_cast<void *>(data), 0, d_dataSize * sizeof(double));
  for (unsigned int i = 0; i < DIM_3D; i++) {
    unsigned int id = i * (DIM_3D + 1);
    data[id] = 1.0;
  }
}

void Transform3D::TransformPoint(Point3D &pt) const {
  double *data = d_data.get();
  double x = data[0] * pt.x + data[1] * pt.y + data[2] * pt.z + data[3];
  double y = data[4] * pt.x + data[5] * pt.y + data[6] * pt.z + data[7];
  double z = data[8] * pt.x + data[9] * pt.y + data[10] * pt.z + data[11];
  pt.x = x;
  pt.y = y;
  pt.z = z;
}

void Transform3D::TransformPoint(double *pt) const {
  double *data = d_data.get();
  double x = data[0] * pt[0] + data[1] * pt[1] + data[2] * pt[2] + data[3];
  double y = data[4] * pt[0] + data[5] * pt[1] + data[6] * pt[2] + data[7];
  double z = data[8] * pt[0] + data[9] * pt[1] + data[10] * pt[2] + data[11];
  pt[0] = x;
  pt[1] = y;
  pt[2] = z;
}

void Transform3D::SetTranslation(const Point3D &move) {
  unsigned int i = DIM_3D - 1;
  double *data = d_data.get();
  data[i] = move.x;
  i += DIM_3D;
  data[i] = move.y;
  i += DIM_3D;
  data[i] = move.z;
  i += DIM_3D;
  data[i] = 1.0;
}

void Transform3D::SetRotation(double angle, AxisType axis) {
  double cosT = cos(angle);
  double sinT = sin(angle);
  this->setToIdentity();
  double *data = d_data.get();
  switch (axis) {
    case X_Axis:
      data[5] = cosT;
      data[6] = -sinT;
      data[9] = sinT;
      data[10] = cosT;
      break;
    case Y_Axis:
      data[0] = cosT;
      data[2] = sinT;
      data[8] = -sinT;
      data[10] = cosT;
      break;
    case Z_Axis:
      data[0] = cosT;
      data[1] = -sinT;
      data[4] = sinT;
      data[5] = cosT;
      break;
  }
}

void Transform3D::SetRotation(double cosT, double sinT, const Point3D &axis) {
  double t = 1 - cosT;
  double X = axis.x;
  double Y = axis.y;
  double Z = axis.z;
  double *data = d_data.get();
  data[0] = t * X * X + cosT;
  data[1] = t * X * Y - sinT * Z;
  data[2] = t * X * Z + sinT * Y;

  data[4] = t * X * Y + sinT * Z;
  data[5] = t * Y * Y + cosT;
  data[6] = t * Y * Z - sinT * X;

  data[8] = t * X * Z - sinT * Y;
  data[9] = t * Y * Z + sinT * X;
  data[10] = t * Z * Z + cosT;
}

void Transform3D::SetRotation(double angle, const Point3D &axis) {
  this->setToIdentity();
  double c = cos(angle);
  double s = sin(angle);
  this->SetRotation(c, s, axis);
}

void Transform3D::SetRotationFromQuaternion(const double quaternion[4]) {
  double q00 = quaternion[0] * quaternion[0];
  double q11 = quaternion[1] * quaternion[1];
  double q22 = quaternion[2] * quaternion[2];
  double q33 = quaternion[3] * quaternion[3];
  double sumSq = q00 + q11 + q22 + q33;

  double q01 = 2 * quaternion[0] * quaternion[1];
  double q02 = 2 * quaternion[0] * quaternion[2];
  double q03 = 2 * quaternion[0] * quaternion[3];
  double q12 = 2 * quaternion[1] * quaternion[2];
  double q13 = 2 * quaternion[1] * quaternion[3];
  double q23 = 2 * quaternion[2] * quaternion[3];
  double *data = d_data.get();
  data[0] = (q00 + q11 - q22 - q33) / sumSq;
  data[1] = (q12 + q03) / sumSq;
  data[2] = (q13 - q02) / sumSq;

  data[4] = (q12 - q03) / sumSq;
  data[5] = (q00 - q11 + q22 - q33) / sumSq;
  data[6] = (q23 + q01) / sumSq;

  data[8] = (q13 + q02) / sumSq;
  data[9] = (q23 - q01) / sumSq;
  data[10] = (q00 - q11 - q22 + q33) / sumSq;
}

void Transform3D::GetRotationAsQuaternion(double quaternion[4]) const {
  const double *data = d_data.get();
  auto R = [data](unsigned int i, unsigned int j) {
    return data[j * DIM_3D + i];
  };
  const double det = R(0, 0) * (R(1, 1) * R(2, 2) - R(1, 2) * R(2, 1)) -
                     R(0, 1) * (R(1, 0) * R(2, 2) - R(1, 2) * R(2, 0)) +
                     R(0, 2) * (R(1, 0) * R(2, 1) - R(1, 1) * R(2, 0));
  PRECONDITION(det > 0.0,
               "GetRotationAsQuaternion requires a proper rotation, not a "
               "reflection");
  // Use shepperd's method
  //  https://www.iri.upc.edu/files/scidoc/2068-Accurate-Computation-of-Quaternions-from-Rotation-Matrices.pdf
  double w, x, y, z;
  const double trace = R(0, 0) + R(1, 1) + R(2, 2);
  if (trace > 0.0) {
    const double s = 2.0 * std::sqrt(trace + 1.0);
    w = 0.25 * s;
    x = (R(2, 1) - R(1, 2)) / s;
    y = (R(0, 2) - R(2, 0)) / s;
    z = (R(1, 0) - R(0, 1)) / s;
  } else if (R(0, 0) > R(1, 1) && R(0, 0) > R(2, 2)) {
    const double s = 2.0 * std::sqrt(1.0 + R(0, 0) - R(1, 1) - R(2, 2));
    w = (R(2, 1) - R(1, 2)) / s;
    x = 0.25 * s;
    y = (R(0, 1) + R(1, 0)) / s;
    z = (R(0, 2) + R(2, 0)) / s;
  } else if (R(1, 1) > R(2, 2)) {
    const double s = 2.0 * std::sqrt(1.0 + R(1, 1) - R(0, 0) - R(2, 2));
    w = (R(0, 2) - R(2, 0)) / s;
    x = (R(0, 1) + R(1, 0)) / s;
    y = 0.25 * s;
    z = (R(1, 2) + R(2, 1)) / s;
  } else {
    const double s = 2.0 * std::sqrt(1.0 + R(2, 2) - R(0, 0) - R(1, 1));
    w = (R(1, 0) - R(0, 1)) / s;
    x = (R(0, 2) + R(2, 0)) / s;
    y = (R(1, 2) + R(2, 1)) / s;
    z = 0.25 * s;
  }
  double norm = std::sqrt(w * w + x * x + y * y + z * z);
  if (w < 0.0) {
    norm = -norm;
  }
  quaternion[0] = w / norm;
  quaternion[1] = x / norm;
  quaternion[2] = y / norm;
  quaternion[3] = z / norm;
}

Transform3D Transform3D::GetInverse() const {
  const double *a = d_data.get();
  PRECONDITION(a[12] == 0.0 && a[13] == 0.0 && a[14] == 0.0 && a[15] == 1.0,
               "GetInverse requires an affine transform");
  // inverse of the 3x3 block from its adjugate
  const double c00 = a[5] * a[10] - a[6] * a[9];
  const double c01 = a[6] * a[8] - a[4] * a[10];
  const double c02 = a[4] * a[9] - a[5] * a[8];
  const double det = a[0] * c00 + a[1] * c01 + a[2] * c02;
  PRECONDITION(std::fabs(det) > 1.0e-12,
               "GetInverse requires an invertible transform");
  const double invDet = 1.0 / det;

  Transform3D res;
  double *r = res.getData();
  r[0] = c00 * invDet;
  r[1] = (a[2] * a[9] - a[1] * a[10]) * invDet;
  r[2] = (a[1] * a[6] - a[2] * a[5]) * invDet;
  r[4] = c01 * invDet;
  r[5] = (a[0] * a[10] - a[2] * a[8]) * invDet;
  r[6] = (a[2] * a[4] - a[0] * a[6]) * invDet;
  r[8] = c02 * invDet;
  r[9] = (a[1] * a[8] - a[0] * a[9]) * invDet;
  r[10] = (a[0] * a[5] - a[1] * a[4]) * invDet;
  // translation: -A^-1 * t
  for (unsigned int i = 0; i < 3; ++i) {
    const unsigned int row = i * DIM_3D;
    r[row + 3] =
        -(r[row] * a[3] + r[row + 1] * a[7] + r[row + 2] * a[11]);
  }
  return res;
}

void Transform3D::Reflect() {
  double *data = d_data.get();
  for (unsigned int i = 0; i < DIM_3D - 1; i++) {
    unsigned int id = i * DIM_3D;
    for (unsigned int j = 0; j < DIM_3D - 1; j++) {
      data[id + j] *= -1.0;
    }
  }
}
}  // namespace RDGeom

RDGeom::Transform3D operator*(const RDGeom::Transform3D &t1,
                              const RDGeom::Transform3D &t2) {
  RDGeom::Transform3D res;
  RDNumeric::multiply(t1, t2, res);
  return res;
};

RDGeom::Point3D operator*(const RDGeom::Transform3D &t,
                          const RDGeom::Point3D &pt) {
  RDGeom::Point3D res = pt;
  t.TransformPoint(res);
  return res;
};
