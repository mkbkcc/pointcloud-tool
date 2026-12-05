#!/usr/bin/env bash
# 构建 + 运行 pct，避免改了代码却跑旧二进制。
# 构建目录默认 ~/build-pct，可用 BUILD_DIR 覆盖：
#   BUILD_DIR=./build ./run.sh samples/plane.ply
set -e
cd "$(dirname "$0")"
BUILD_DIR="${BUILD_DIR:-$HOME/build-pct}"
cmake --build "$BUILD_DIR" -j4
exec "$BUILD_DIR/pct" "$@"
