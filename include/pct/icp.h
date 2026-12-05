#pragma once

#include <pct/register.h>

#include <cstddef>
#include <limits>
#include <vector>

namespace pct {

struct IcpOptions {
	int maxIterations = 30;
	double tolerance = 1e-6;
	double maxCorrespondenceDistance = 0.0;  // 0 = 不设上限

	double trimRatio = 0.0;       // 固定保留比例，(0,1) 生效
	int trimMinPairs = 50;        // 对应点少于此数就不 trim
	double trimMedianK = 0.0;     // 保留距离 <= k * 中位数 的对应点
	int trimWarmup = 0;           // 前 N 轮不 trim，第一段只跑点到点
	bool pointToPlane = false;    // 点到面误差（需要 dst 法线）
	int normalK = 20;             // 估算 dst 法线的邻域大小
};

struct IcpResult {
	RigidTransform T;             // src -> dst 的总变换，已包含初值
	double rmse = 0.0;            // 最后一轮的对应距离均方根（在更新 T 之前的那批对应点上算）
	std::size_t pairs = 0;        // 最后一轮参与解算的对应点数（trim 之后，同样对应更新前的 T）
	int iterations = 0;           // 实际迭代轮数
	bool converged = false;       // true = 因 ΔRMSE 达标退出；false 也可能是撞上限
	std::vector<double> history;  // 每轮 RMSE，用来验「单调不上升」

	// 返回前按**最终 T** 重新匹配一次得到的对应误差，与返回的 T 同一状态。
	// 这是「最终对应误差」，不是「配准正确」的证明：部分重叠时目标被拉偏，
	// 角度正确反而可能让这个数变大（见 README）。
	// 默认值是 NaN 而不是 0：点数不足时函数提前返回，这里没被赋值，
	// 若默认 0 就会被读成「零误差」。只要 finalPairs == 0，它就一定是 NaN。
	double finalRmse = std::numeric_limits<double>::quiet_NaN();
	std::size_t finalPairs = 0;
};

// 迭代最近点配准。要求 dst 至少 3 个点，否则返回 init 原样（converged = false）。
IcpResult icp(const PointSet& src, const PointSet& dst, const RigidTransform& init,
              const IcpOptions& opt = IcpOptions{});

RigidTransform compose(const RigidTransform& a, const RigidTransform& b);

double squaredDist(const PointD& a, const PointD& b);

}  // namespace pct
