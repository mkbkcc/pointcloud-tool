// 刚体配准的验收。分两段，每段能独立定位错误：

#include <pct/register.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

namespace {

using pct::PointD;
using pct::PointSet;
using pct::RigidTransform;

PointD pt(double x, double y, double z) {
	return PointD{x, y, z};
}

// 固定种子，每次跑出的点完全一样 —— 出错才能复现。
PointSet randomPoints(std::size_t n, unsigned seed, double extent) {
	std::mt19937 rng(seed);
	std::uniform_real_distribution<double> dist(-extent, extent);
	PointSet out;
	out.reserve(n);
	for (std::size_t i = 0; i < n; ++i) {
		out.push_back(pt(dist(rng), dist(rng), dist(rng)));
	}
	return out;
}

// 绕任意轴旋转 + 平移（Rodrigues 公式）。轴不必事先归一化。
RigidTransform makeTransform(double ax, double ay, double az, double degrees,
                             const double t[3]) {
	const double len = std::sqrt(ax * ax + ay * ay + az * az);
	ax /= len;
	ay /= len;
	az /= len;

	const double a = degrees * 3.14159265358979323846 / 180.0;
	const double c = std::cos(a);
	const double s = std::sin(a);
	const double v = 1.0 - c;

	RigidTransform T;
	T.R[0][0] = c + ax * ax * v;
	T.R[0][1] = ax * ay * v - az * s;
	T.R[0][2] = ax * az * v + ay * s;
	T.R[1][0] = ay * ax * v + az * s;
	T.R[1][1] = c + ay * ay * v;
	T.R[1][2] = ay * az * v - ax * s;
	T.R[2][0] = az * ax * v - ay * s;
	T.R[2][1] = az * ay * v + ax * s;
	T.R[2][2] = c + az * az * v;

	T.t[0] = t[0];
	T.t[1] = t[1];
	T.t[2] = t[2];
	return T;
}

// 两个 3x3 矩阵逐元素最大绝对差。
double maxAbsDiff(const double A[3][3], const double B[3][3]) {
	double worst = 0.0;
	for (int i = 0; i < 3; ++i) {
		for (int j = 0; j < 3; ++j) {
			worst = std::max(worst, std::fabs(A[i][j] - B[i][j]));
		}
	}
	return worst;
}

double orthoError(const double Q[3][3]) {
	double worst = 0.0;
	for (int i = 0; i < 3; ++i) {
		for (int j = 0; j < 3; ++j) {
			double dot = 0.0;
			for (int k = 0; k < 3; ++k) {
				dot += Q[k][i] * Q[k][j];
			}
			const double want = (i == j) ? 1.0 : 0.0;
			worst = std::max(worst, std::fabs(dot - want));
		}
	}
	return worst;
}

bool checkSvd(const char* name, const double M[3][3]) {
	const pct::Svd3 s = pct::svd3(M);

	double rec[3][3];
	for (int i = 0; i < 3; ++i) {
		for (int j = 0; j < 3; ++j) {
			double sum = 0.0;
			for (int k = 0; k < 3; ++k) {
				sum += s.U[i][k] * s.S[k] * s.V[j][k];
			}
			rec[i][j] = sum;
		}
	}

	const double recErr = maxAbsDiff(rec, M);
	const double orthoU = orthoError(s.U);
	const double orthoV = orthoError(s.V);

	bool orderOk = (s.S[0] >= -1e-12) && (s.S[0] + 1e-12 >= s.S[1]) &&
	               (s.S[1] + 1e-12 >= s.S[2]);

	const bool ok = (recErr < 1e-12) && (orthoU < 1e-12) && (orthoV < 1e-12) && orderOk;

	std::printf("%-22s %s  rec=%.2e  U^tU-I=%.2e  V^tV-I=%.2e  S=(%.3e %.3e %.3e)%s\n",
	            name, ok ? "PASS" : "FAIL", recErr, orthoU, orthoV, s.S[0], s.S[1],
	            s.S[2], orderOk ? "" : "  [S not descending/non-negative]");
	return ok;
}

bool checkSolve(const char* name, const PointSet& src, const RigidTransform& truth,
                double tol) {
	const PointSet dst = pct::applyTransform(src, truth);
	RigidTransform got;
	if (!pct::solveRigidTransform(src, dst, got)) {
		std::printf("%-22s FAIL  solveRigidTransform 返回 false\n", name);
		return false;
	}

	double rErr = 0.0;
	for (int i = 0; i < 3; ++i) {
		for (int j = 0; j < 3; ++j) {
			rErr = std::max(rErr, std::fabs(got.R[i][j] - truth.R[i][j]));
		}
	}
	double tErr = 0.0;
	for (int i = 0; i < 3; ++i) {
		tErr = std::max(tErr, std::fabs(got.t[i] - truth.t[i]));
	}

	const double det = pct::det3(got.R);
	const double rms = pct::rmseIndexed(src, dst, got);

	// 镜像阵会让 R 元素全对、det 却是 -1 —— 所以 det 必须单独判。
	const bool detOk = std::fabs(det - 1.0) < 1e-9;
	const bool ok = (rErr < tol) && (tErr < tol) && detOk;

	std::printf("%-22s %s  R=%.2e  t=%.2e  det=%+.9f  rmse=%.2e%s\n", name,
	            ok ? "PASS" : "FAIL", rErr, tErr, det, rms,
	            detOk ? "" : "  [MIRROR: det != +1]");
	return ok;
}

}  // namespace

int main() {
	int fails = 0;
	int total = 0;

	std::printf("== svd3: U*S*V^T == M ? ==\n");
	{
		// 1) 一般非对称阵。条件数中等，最平常的一关。
		const double m1[3][3] = {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 10.0}};
		++total;
		if (!checkSvd("general 3x3", m1)) ++fails;
	}
	{
		// 2) 对称阵。U 和 V 应该相等（差符号），但测试只验还原，不假设这一点。
		const double m2[3][3] = {{4.0, 1.0, 0.5}, {1.0, 3.0, 0.2}, {0.5, 0.2, 1.0}};
		++total;
		if (!checkSvd("symmetric", m2)) ++fails;
	}
	{
		const double m3[3][3] = {{1.0, 2.0, 0.0}, {3.0, 4.0, 0.0}, {5.0, 6.0, 0.0}};
		++total;
		if (!checkSvd("rank 2 (coplanar)", m3)) ++fails;
	}

	std::printf("\n== solveRigidTransform: 反解已知变换 ==\n");
	const PointSet cloud = randomPoints(200, 12345u, 2.0);

	{
		const double t[3] = {5.0, -2.0, 3.0};
		++total;
		if (!checkSolve("translate (5,-2,3)", cloud, makeTransform(0, 0, 1, 0.0, t), 1e-12)) {
			++fails;
		}
	}
	{
		const double t[3] = {0.0, 0.0, 0.0};
		++total;
		if (!checkSolve("rotate z 30deg", cloud, makeTransform(0, 0, 1, 30.0, t), 1e-12)) {
			++fails;
		}
	}
	{
		// 6) 一般情形：绕 (1,1,0) 转 37° 再平移。
		const double t[3] = {1.5, -0.7, 2.2};
		++total;
		if (!checkSolve("rot(1,1,0) 37deg + t", cloud,
		                makeTransform(1, 1, 0, 37.0, t), 1e-12)) {
			++fails;
		}
	}
	{
		PointSet flat = cloud;
		for (PointD& p : flat) {
			p[2] = 0.0;
		}
		const double t[3] = {0.3, -1.1, 0.9};
		++total;
		if (!checkSolve("coplanar (z=0)", flat, makeTransform(1, 2, 3, 50.0, t), 1e-9)) {
			++fails;
		}
	}
	{
		PointSet line;
		for (int i = 0; i < 10; ++i) {
			line.push_back(pt(i * 0.5, i * 0.5, i * 0.5));
		}
		RigidTransform got;
		const bool solved = pct::solveRigidTransform(line, line, got);
		bool finite = solved;
		for (int i = 0; i < 3; ++i) {
			for (int j = 0; j < 3; ++j) {
				if (!std::isfinite(got.R[i][j])) finite = false;
			}
			if (!std::isfinite(got.t[i])) finite = false;
		}
		// 共线只约束一个方向，旋转不唯一；但返回的必须是**合法刚体变换**：
		// 正交且 det = +1，否则调用方拿到的是一个会缩放的点变换。
		const double ortho = orthoError(got.R);
		const double det = pct::det3(got.R);
		const bool ok = solved && finite && (ortho < 1e-9) && (std::fabs(det - 1.0) < 1e-9);
		std::printf("%-22s %s  solved=%s finite=%s  R^tR-I=%.1e  det=%+.6f\n",
		            "degenerate collinear", ok ? "PASS" : "FAIL", solved ? "yes" : "no",
		            finite ? "yes" : "no", ortho, det);
		++total;
		if (!ok) ++fails;
	}
	{
		PointSet two;
		two.push_back(pt(0.0, 0.0, 0.0));
		two.push_back(pt(1.0, 0.0, 0.0));
		// 少于 3 点：解不出唯一旋转，必须明确报告失败，不能用单位变换顶替。
		RigidTransform got;
		const bool solved = pct::solveRigidTransform(two, two, got);
		const bool identity = (got.R[0][0] == 1.0 && got.R[1][1] == 1.0 && got.R[2][2] == 1.0);
		std::printf("%-22s %s  solved=%s（应为 no，且不写 out）\n", "too few points (2)",
		            (!solved && identity) ? "PASS" : "FAIL", solved ? "yes" : "no");
		++total;
		if (solved || !identity) ++fails;
	}
	{
		// rank 0 / rank 1：上一版这里会留下零列，构造出非正交的 U。
		const double zero[3][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
		if (!checkSvd("rank 0 (all zero)", zero)) ++fails;
		++total;
		const double rank1[3][3] = {{1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
		if (!checkSvd("rank 1 (single axis)", rank1)) ++fails;
		++total;
	}

	std::printf("\n%d / %d passed\n", total - fails, total);
	return (fails == 0) ? 0 : 1;
}
