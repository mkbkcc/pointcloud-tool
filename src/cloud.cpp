#include <pct/cloud.h>

#include <algorithm>

namespace pct {

	Bounds Cloud::bounds() const noexcept {
		Bounds b;
		if (pts_.empty()) {
			return b;
		}

		// 用第一个点做初值，比用 FLT_MAX 干净：不需要 <limits>，也不会因初值取错而漏掉边界。
		b.min = pts_.front();
		b.max = pts_.front();

		for (const Point& p : pts_) {
			b.min.x = std::min(b.min.x, p.x);
			b.max.x = std::max(b.max.x, p.x);
			b.min.y = std::min(b.min.y, p.y);
			b.max.y = std::max(b.max.y, p.y);
			b.min.z = std::min(b.min.z, p.z);
			b.max.z = std::max(b.max.z, p.z);
		}

		b.valid = true;
		return b;
	}

	Point Cloud::centroid() const noexcept {
		if (pts_.empty()) {
			return Point{};
		}
		float x = 0, y = 0, z = 0;
		for (const Point& p : pts_) {
			x += p.x;
			y += p.y;
			z += p.z;
		}
		x /= pts_.size();
		y /= pts_.size();
		z /= pts_.size();
		return Point{x, y, z};
	}

}  // namespace pct
