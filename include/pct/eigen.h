#pragma once

#include <pct/cloud.h>

namespace pct {

struct Mat3 {
	float m[3][3] = {{0.0f, 0.0f, 0.0f},
	                 {0.0f, 0.0f, 0.0f},
	                 {0.0f, 0.0f, 0.0f}};
};

struct Eigen3 {
	float val[3] = {0.0f, 0.0f, 0.0f};  // 升序
	Point vec[3];                        // vec[i] 与 val[i] 对应，单位向量
};

Eigen3 jacobiEigen(const Mat3& A);

}  // namespace pct
