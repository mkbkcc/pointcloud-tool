#pragma once

#include <pct/cloud.h>
#include <pct/kdtree.h>

#include <cstddef>
#include <vector>

namespace pct {

// 一个点的法线估计结果。
struct NormalEstimate {
	Point direction;  // 单位向量。方向未定：n 和 -n 描述的是同一个平面。
	float curvature;  // λ0 / (λ0+λ1+λ2)。平面趋于 0，越弯越大。
};

std::vector<NormalEstimate> estimateNormals(const Cloud& in, const KdTree& tree, std::size_t k);

void orientTowardsViewpoint(const Cloud& in, std::vector<NormalEstimate>& normals,
                            const Point& viewpoint);

}  // namespace pct
