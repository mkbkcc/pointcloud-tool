cmake_minimum_required(VERSION 3.16)

project(pointcloud_tool LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# 警告选项按编译器分流。MSVC 不认 -Wall/-Wextra，会报 D9002 然后忽略。
# /utf-8 是 MSVC 必须的：源文件是 UTF-8，而 MSVC 默认按系统代码页(GBK)解析，
#   中文注释会触发 C4819，严重时会把后面的代码一起吃掉。
if (MSVC)
    set(PCT_WARN_FLAGS /W4 /utf-8)
else()
    set(PCT_WARN_FLAGS -Wall -Wextra)
endif()

# 模块：pct_core 是静态库，没有 main。
# 以后新增 .cpp 必须加进这个列表，否则链接时报 undefined reference。
add_library(pct_core STATIC
    src/cloud.cpp
    src/ply_reader.cpp
    src/ply_writer.cpp
    src/voxel.cpp
    src/kdtree.cpp
    src/eigen.cpp
    src/normal.cpp
    src/register.cpp
    src/icp.cpp

    include/pct/cloud.h
    include/pct/ply_reader.h
    include/pct/ply_writer.h
    include/pct/voxel.h
    include/pct/kdtree.h
    include/pct/eigen.h
    include/pct/normal.h
    include/pct/register.h
    include/pct/icp.h
)

# PUBLIC 的含义：谁链接 pct_core，谁就自动获得这个头文件搜索路径。
target_include_directories(pct_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_options(pct_core PRIVATE ${PCT_WARN_FLAGS})

# 可执行文件：只有 main.cpp，业务逻辑一律不放这里。
add_executable(pct
    src/main.cpp
)

# PRIVATE 的含义：这个依赖不对外传递。依赖方向是 pct -> pct_core，单向。
target_link_libraries(pct PRIVATE pct_core)
target_compile_options(pct PRIVATE ${PCT_WARN_FLAGS})

# 命令行工具：真的拿两条点云跑一次配准，可选把结果写成 PLY。
# 和 pct 的分工：pct 是「体检」（点数/包围盒/法线/kd 树），align 是「干活」。
add_executable(align
    src/align.cpp
)
target_link_libraries(align PRIVATE pct_core)
target_compile_options(align PRIVATE ${PCT_WARN_FLAGS})

# 验收程序放在 BUILD_TESTING 开关里：-DBUILD_TESTING=OFF 时连这些可执行文件都不构建，
# 只留 pct 和 align 两个工具。
include(CTest)
if (BUILD_TESTING)

# 第二个可执行文件：KNN 的对照测试（暴力法 vs kd 树）。
# 它能成立的前提是 pct_core 里没有 main —— 两个 exe 各自带一个入口。
add_executable(knn_check
    src/knn_check.cpp
)
target_link_libraries(knn_check PRIVATE pct_core)
target_compile_options(knn_check PRIVATE ${PCT_WARN_FLAGS})

# 第三个可执行文件：特征分解的自验（A·v = λ·v）。
add_executable(eigen_check
    src/eigen_check.cpp
)
target_link_libraries(eigen_check PRIVATE pct_core)
target_compile_options(eigen_check PRIVATE ${PCT_WARN_FLAGS})

# 第四个可执行文件：暴力法找"最薄方向"，和 Jacobi 的结果对撞。
# 它完全不用矩阵，只做投影 + 算方差，所以能独立验证 vec[0] 的几何含义。
add_executable(brute_normal
    src/brute_normal.cpp
)
target_link_libraries(brute_normal PRIVATE pct_core)
target_compile_options(brute_normal PRIVATE ${PCT_WARN_FLAGS})

# 第五个可执行文件：法线的验收（单位长度、方向、曲率、消歧）。
add_executable(normal_check
    src/normal_check.cpp
)
target_link_libraries(normal_check PRIVATE pct_core)
target_compile_options(normal_check PRIVATE ${PCT_WARN_FLAGS})

# 第六个可执行文件：刚体配准的验收（SVD 还原 + 反解已知变换）。
add_executable(register_check
    src/register_check.cpp
)
target_link_libraries(register_check PRIVATE pct_core)
target_compile_options(register_check PRIVATE ${PCT_WARN_FLAGS})

# 第八个可执行文件：ICP 的验收（初值容忍度 / 部分重叠 / 离群点 / 收敛性）。
add_executable(icp_check
    src/icp_check.cpp
)
target_link_libraries(icp_check PRIVATE pct_core)
target_compile_options(icp_check PRIVATE ${PCT_WARN_FLAGS})

# 第九个可执行文件：PLY 读取器的验收（三种编码 / 属性布局 / 拒绝非法输入）。
# 手工拼字节写到临时目录，所以不依赖 samples/ 里的任何文件，也不依赖工作目录。
add_executable(ply_check
    src/ply_check.cpp
)
target_link_libraries(ply_check PRIVATE pct_core)
target_compile_options(ply_check PRIVATE ${PCT_WARN_FLAGS})

# 第十个可执行文件：体素降采样（网格划分 / 合并质心 / 非法 leafSize）。
add_executable(voxel_check
    src/voxel_check.cpp
)
target_link_libraries(voxel_check PRIVATE pct_core)
target_compile_options(voxel_check PRIVATE ${PCT_WARN_FLAGS})

# 第七个可执行文件：和 PCL 官方实现逐项对撞。
# 用 QUIET 而不是 REQUIRED：Windows 侧没装 PCL，这个 target 应该整个消失，
# 而不是让整套 CMake 配置失败。WSL 侧装了 PCL 1.12，会自动启用。
find_package(PCL QUIET COMPONENTS common filters search kdtree features)
if (PCL_FOUND)
    add_executable(pcl_compare
        src/pcl_compare.cpp
    )
    # SYSTEM：PCL 头文件里的警告不计入我们自己的 -Wall/-Wextra 报告
    target_include_directories(pcl_compare SYSTEM PRIVATE ${PCL_INCLUDE_DIRS})
    target_link_libraries(pcl_compare PRIVATE pct_core ${PCL_LIBRARIES})
    target_compile_options(pcl_compare PRIVATE ${PCT_WARN_FLAGS})
    message(STATUS "PCL ${PCL_VERSION} found -> target pcl_compare enabled")
else()
    message(STATUS "PCL not found -> target pcl_compare skipped")
endif()

# ==================== 验收：挂到 CTest ====================
# 让「跑一遍验收」变成一条命令 `ctest --output-on-failure`。
# 用例传绝对路径：ctest 的工作目录是 build 目录，用相对路径找 samples/ 会失败。

    set(PCT_SAMPLES ${CMAKE_CURRENT_SOURCE_DIR}/samples)

    # 无参数：自造数据，不依赖任何文件
    add_test(NAME eigen    COMMAND eigen_check)
    add_test(NAME ply      COMMAND ply_check)
    add_test(NAME register COMMAND register_check)
    add_test(NAME voxel    COMMAND voxel_check)
    add_test(NAME icp      COMMAND icp_check)

    # 需要样本文件
    add_test(NAME knn    COMMAND knn_check    ${PCT_SAMPLES}/plane.ply 8)
    add_test(NAME normal COMMAND normal_check ${PCT_SAMPLES}/plane.ply 20)
    add_test(NAME brute  COMMAND brute_normal ${PCT_SAMPLES}/plane.ply 20)
    add_test(NAME cli    COMMAND pct          ${PCT_SAMPLES}/plane.ply)

    # 端到端：拿一条点云自己配自己，变换必须是恒等（角度 0）
    add_test(NAME align  COMMAND align ${PCT_SAMPLES}/random2000.ply ${PCT_SAMPLES}/random2000.ply)

    # 真实几何合成对照：不丢点必须精确还原（硬指标）。
    # CI 里没有 bunny，所以用 samples/wave.ply 代替 —— 要验的是「施加已知旋转
    # 能否原样解回来」，与物体形状无关；换 bunny 只是把「数据有多脏」这一维加上。
    add_test(NAME synth  COMMAND icp_check --synth ${PCT_SAMPLES}/wave.ply --angle 30)

    # 自适应 trim + 两段式：走一遍新代码路径，并保证「不删点必须精确」仍然成立。
    # trim 关闭时是另一条路径，两个用例都要有 —— 否则改坏了其中一条没人发现。
    add_test(NAME synth_trim COMMAND icp_check --synth ${PCT_SAMPLES}/wave.ply --angle 30
             --trim-median 2)

    # 点到面：wave.ply 是单面数据，6×6 天然秩亏 —— 正好用来验「回退到 Kabsch」这条路径
    # 不会把结果搞坏（硬指标仍要求 0.0000°）。
    add_test(NAME synth_ptp COMMAND icp_check --synth ${PCT_SAMPLES}/wave.ply --angle 30
             --ptp --trim-median 2 --trim-warmup 10)

    # PCL 对撞：只有装了 PCL 才有这个 target，用例也要条件注册，
    # 否则 CI 上会多出一条「找不到可执行文件」的失败 —— 看起来像代码坏了。
    if (PCL_FOUND)
        add_test(NAME pcl COMMAND pcl_compare ${PCT_SAMPLES}/plane.ply 8)
    endif()
endif()
