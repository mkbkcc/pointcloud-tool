// 体素降采样的验收：正常划分 + 非法/退化 leafSize 必须被拒绝。
// 不依赖样本文件，点云在内存里造。

#include <pct/cloud.h>
#include <pct/voxel.h>

#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>

namespace {

	int fails = 0;
	int total = 0;

	void expectThrow(const char* name, float leaf) {
		++total;
		bool threw = false;
		try {
			pct::Cloud one;
			one.push(pct::Point{0.0f, 0.0f, 0.0f});
			(void)pct::voxelDownsample(one, leaf);
		}
		catch (const std::invalid_argument&) {
			threw = true;
		}
		catch (...) {
			threw = false;
		}
		std::printf("%-24s %s  leaf=%.3g 抛 invalid_argument=%s\n", name,
		            threw ? "PASS" : "FAIL", static_cast<double>(leaf), threw ? "yes" : "no");
		if (!threw) ++fails;
	}

}  // namespace

int main() {
	// 1) 8 个角点落在 8 个体素里
	{
		pct::Cloud cube;
		for (int i = 0; i < 2; ++i) {
			for (int j = 0; j < 2; ++j) {
				for (int k = 0; k < 2; ++k) {
					cube.push(pct::Point{static_cast<float>(i), static_cast<float>(j),
					                     static_cast<float>(k)});
				}
			}
		}
		const pct::Cloud out = pct::voxelDownsample(cube, 1.0f);
		++total;
		const bool ok = (out.size() == 8);
		std::printf("%-24s %s  8 点 leaf=1 -> %zu 个体素\n", "grid of 8 corners",
		            ok ? "PASS" : "FAIL", out.size());
		if (!ok) ++fails;
	}

	// 2) 同一体素内的点被合并成一个，且坐标是质心
	{
		pct::Cloud clump;
		clump.push(pct::Point{0.1f, 0.1f, 0.1f});
		clump.push(pct::Point{0.3f, 0.1f, 0.1f});
		clump.push(pct::Point{0.2f, 0.1f, 0.1f});
		const pct::Cloud out = pct::voxelDownsample(clump, 1.0f);
		++total;
		const bool ok = (out.size() == 1) &&
			(std::fabs(out.points()[0].x - 0.2f) < 1e-6f);
		std::printf("%-24s %s  3 点同体素 -> %zu 点，x=%.3f\n", "merge to centroid",
		            ok ? "PASS" : "FAIL", out.size(),
		            out.empty() ? 0.0 : static_cast<double>(out.points()[0].x));
		if (!ok) ++fails;
	}

	// 3) 负坐标和原点必须分到不同体素（floor 而不是截断）
	{
		pct::Cloud two;
		two.push(pct::Point{0.5f, 0.0f, 0.0f});
		two.push(pct::Point{-0.5f, 0.0f, 0.0f});
		const pct::Cloud out = pct::voxelDownsample(two, 1.0f);
		++total;
		const bool ok = (out.size() == 2);
		std::printf("%-24s %s  +0.5 / -0.5 -> %zu 个体素\n", "floor handles negative",
		            ok ? "PASS" : "FAIL", out.size());
		if (!ok) ++fails;
	}

	// 4) 非有限坐标被跳过，不产生错格索引
	{
		pct::Cloud bad;
		bad.push(pct::Point{0.1f, 0.1f, 0.1f});
		const float nan = std::numeric_limits<float>::quiet_NaN();
		bad.push(pct::Point{nan, 0.0f, 0.0f});
		bad.push(pct::Point{std::numeric_limits<float>::infinity(), 0.0f, 0.0f});
		const pct::Cloud out = pct::voxelDownsample(bad, 0.5f);
		++total;
		const bool ok = (out.size() == 1);
		std::printf("%-24s %s  含 NaN/Inf 的 3 点 -> %zu 点\n", "skip non-finite",
		            ok ? "PASS" : "FAIL", out.size());
		if (!ok) ++fails;
	}

	// 5) 非法 leafSize 必须抛异常（NaN 是这一版补的）
	expectThrow("leafSize = 0", 0.0f);
	expectThrow("leafSize < 0", -1.0f);
	expectThrow("leafSize = NaN", std::numeric_limits<float>::quiet_NaN());
	expectThrow("leafSize = +Inf", std::numeric_limits<float>::infinity());

	std::printf("\n%d / %d passed\n", total - fails, total);
	return (fails == 0) ? 0 : 1;
}
