#include <pct/voxel.h>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <cstddef>
namespace pct {
	Cloud voxelDownsample(const Cloud& in, float leafSize) {
		// 只判 <=0 会漏掉 NaN：NaN 的任何比较都是 false，会一路走到 floor(NaN)→int。
		if (!std::isfinite(leafSize) || leafSize <= 0.0f) {
			throw std::invalid_argument("leafSize must be finite and positive");
		}
		struct Acc {
			double sx = 0.0;
			double sy = 0.0;
			double sz = 0.0;
			std::size_t n = 0;
		};
		std::map<std::tuple<int, int, int>, Acc>grid;
		for (const Point& p : in.points()) {
			// 非有限值直接跳过：floor(NaN) 转 int 是未定义行为，
			// 坐标超出 int 范围时 floor 也会溢出，两种情况都会静默产出错格的索引。
			if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
				continue;
			}
			const double qx = static_cast<double>(p.x) / leafSize;
			const double qy = static_cast<double>(p.y) / leafSize;
			const double qz = static_cast<double>(p.z) / leafSize;
			const double lim = 2147483647.0;
			if (std::fabs(qx) > lim || std::fabs(qy) > lim || std::fabs(qz) > lim) {
				continue;
			}
			const int ix = static_cast<int>(std::floor(qx));
			const int iy = static_cast<int>(std::floor(qy));
			const int iz = static_cast<int>(std::floor(qz));
			Acc& a = grid[std::make_tuple(ix, iy, iz)];
			a.sx += p.x;
			a.sy += p.y;
			a.sz += p.z;
			a.n++;
		}
		Cloud out;
		out.reserve(grid.size());
		for (const auto& kv : grid) {
			const Acc& a = kv.second;
			const double n = static_cast<double>(a.n);
			out.push(Point{ static_cast<float>(a.sx / n),static_cast<float>(a.sy / n),static_cast<float>(a.sz / n) });
		}
		return out;
	}
}
