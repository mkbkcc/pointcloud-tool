#include <pct/voxel.h>
#include <cmath>
#include <map>
#include <stdexcept>
#include <tuple>
#include <cstddef>
namespace pct {
	Cloud voxelDownsample(const Cloud& in, float leafSize) {
		if (leafSize <= 0.0f) {
			throw std::invalid_argument("leafSize must be positive");
		}
		struct Acc {
			double sx = 0.0;
			double sy = 0.0;
			double sz = 0.0;
			std::size_t n = 0;
		};
		std::map<std::tuple<int, int, int>, Acc>grid;
		for (const Point& p : in.points()) {
			const int ix = static_cast<int>(std::floor(p.x / leafSize));
			const int iy = static_cast<int>(std::floor(p.y / leafSize));
			const int iz = static_cast<int>(std::floor(p.z / leafSize));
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
