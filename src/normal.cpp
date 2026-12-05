#include <pct/normal.h>

#include <pct/eigen.h>

#include <algorithm>

namespace pct {

namespace {

Mat3 covarianceOf(const std::vector<std::size_t>& idx, const KdTree& tree) {
	const double n = static_cast<double>(idx.size());

	double c[3] = {0.0, 0.0, 0.0};
	for (std::size_t i : idx) {
		const Point& p = tree.pointAt(i);
		c[0] += p.x;
		c[1] += p.y;
		c[2] += p.z;
	}
	c[0] /= n;
	c[1] /= n;
	c[2] /= n;

	double s[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
	for (std::size_t i : idx) {
		const Point& p = tree.pointAt(i);
		const double d[3] = {p.x - c[0], p.y - c[1], p.z - c[2]};
		for (int a = 0; a < 3; ++a) {
			for (int b = 0; b < 3; ++b) {
				s[a][b] += d[a] * d[b];
			}
		}
	}

	Mat3 out;
	for (int a = 0; a < 3; ++a) {
		for (int b = 0; b < 3; ++b) {
			out.m[a][b] = static_cast<float>(s[a][b] / n);
		}
	}
	return out;
}

}  // namespace

std::vector<NormalEstimate> estimateNormals(const Cloud& in, const KdTree& tree, std::size_t k) {
	std::vector<NormalEstimate> out;
	out.reserve(in.size());

	for (const Point& q : in.points()) {
		const std::vector<std::size_t> idx = tree.knn(q, k);
		if (idx.size() < 3) {
			out.push_back(NormalEstimate{Point{0.0f, 0.0f, 0.0f}, 0.0f});
			continue;
		}

		const Mat3 C = covarianceOf(idx, tree);
		const Eigen3 e = jacobiEigen(C);

		const float total = e.val[0] + e.val[1] + e.val[2];
		const float curvature = (total > 0.0f) ? (e.val[0] / total) : 0.0f;

		out.push_back(NormalEstimate{e.vec[0], curvature});
	}
	return out;
}

void orientTowardsViewpoint(const Cloud& in, std::vector<NormalEstimate>& normals,
                            const Point& viewpoint) {
	const std::size_t n = std::min(in.size(), normals.size());
	for (std::size_t i = 0; i < n; ++i) {
		const Point& p = in.points()[i];
		Point& d = normals[i].direction;

		const float vx = viewpoint.x - p.x;
		const float vy = viewpoint.y - p.y;
		const float vz = viewpoint.z - p.z;

		// 法线背对视点（夹角 > 90°）时翻转。
		if (d.x * vx + d.y * vy + d.z * vz < 0.0f) {
			d.x = -d.x;
			d.y = -d.y;
			d.z = -d.z;
		}
	}
}

}  // namespace pct
