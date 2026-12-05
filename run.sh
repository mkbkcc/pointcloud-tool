#!/usr/bin/env bash
# 构建 + 运行，一步到位。
#
# 为什么绑在一起：改了 .cpp 忘了 build，跑出来的还是旧二进制。
# 那种输出最坑 —— 它不会报错，只是安静地给你上一次的结果，
# 让你以为改动没生效、或者以为自己写错了。
set -e
cd "$(dirname "$0")"
cmake --build ~/build-pct -j4
exec ~/build-pct/pct "$@"
