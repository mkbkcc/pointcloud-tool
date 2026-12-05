#pragma once

#include <pct/cloud.h>

#include <array>
#include <cstddef>
#include <vector>

namespace pct {

using PointD = std::array<double, 3>;
using PointSet = std::vector<PointD>;

// 刚体变换：x' = R * x + t。默认构造就是单位变换（不旋转、不平移）。
struct RigidTransform {
	double R[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
	double t[3] = {0.0, 0.0, 0.0};
};

struct Svd3 {
	double U[3][3] = {{0.0}};
	double S[3] = {0.0, 0.0, 0.0};
	double V[3][3] = {{0.0}};
};

Svd3 svd3(const double M[3][3]);

double det3(const double M[3][3]);

RigidTransform solveRigidTransform(const PointSet& src, const PointSet& dst);

// 施加变换，返回新点集，不修改入参。
PointSet applyTransform(const PointSet& src, const RigidTransform& T);

double rmseIndexed(const PointSet& src, const PointSet& dst, const RigidTransform& T);

// float 点云 -> double 点集。
PointSet toPointSet(const Cloud& cloud);

}  // namespace pct
