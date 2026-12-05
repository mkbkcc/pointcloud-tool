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

// Kabsch/SVD 刚体配准。输入无效（数量不一致或不足 3 点）时返回 false，out 保持不变 ——
// 不能再用「单位变换」兼作错误码，否则调用方分不清「合法恒等解」和「没算」。
// 退化几何（共线、重合点）仍返回 true：R 保证是正交阵且 det = +1，只是旋转不唯一。
bool solveRigidTransform(const PointSet& src, const PointSet& dst, RigidTransform& out);

// 施加变换，返回新点集，不修改入参。
PointSet applyTransform(const PointSet& src, const RigidTransform& T);

double rmseIndexed(const PointSet& src, const PointSet& dst, const RigidTransform& T);

// float 点云 -> double 点集。
PointSet toPointSet(const Cloud& cloud);

}  // namespace pct
