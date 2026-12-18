// ============================================================================
// locus_squarefree.hpp — 正维数解集的 square-free 约化与曲线化描述
//
// 背景：图曲面 f1−f2=0 求交时，若 f 有重因子（例如 (s−t)^2），区间求值 [f] 的
// 依赖性膨胀会把"一条曲线"兜成上万个小盒子的"盒带"，覆盖 ≠ 答案。
// 本模块先把 f 约化成 square-free 部分 g = f / gcd(f, ∂f/∂s, ∂f/∂t)，
// 再用 g（梯度不恒为零）做区间排除 + 链连通性判定，得到 1-D 描述：
//   排除盒 / 保留盒 / 连通链数 / 最长链盒数 / 是否首尾贯通 / 是否唯一分支。
// ============================================================================
#pragma once
#include <vector>
#include <string>

namespace nurbs {

// 二元幂基多项式 f(s,t) = Σ a[i][j] s^i t^j
struct BiPoly {
    std::vector<std::vector<double>> a;
    double eval(double s, double t) const;
    int degS() const;
    int degT() const;
    double maxAbs() const;
};

// g = f / gcd(f, f_s, f_t)（按 t 方向的伪余式序列求 gcd，再线性反卷积除去）
// 返回 false 表示 f 已 square-free 或除不尽（后者 why 给出残差）
bool squareFreePart(const BiPoly& f, BiPoly& g, double* residual = nullptr);

// 平方因子的最小二乘恢复（伪余式序列数值退化时的后备路径）。
// 对 f ≈ q·g 做交替最小二乘（次数按候选 (degS q, degT q) 枚举，首项系数开方作初值），
// 只在 f 为完全平方（|q−g| 相对 < 1e-6）时接受，返回 q；残差在独立验证网格上计算，
// 不用拟合样本自证。返回 false 表示该次数下恢复失败。
bool squareFactorLS(const BiPoly& f, BiPoly& q, double* residual = nullptr);

// 区间排除 + 细分得到的保留盒集合（只保留可能与 g=0 相交的盒子）
struct LocusBox { double s0, s1, t0, t1; };

struct LocusReport {
    long long excluded = 0;
    long long kept = 0;
    long long subdiv = 0;
    int chains = 0;               // 8-连通分量数
    long long largestChain = 0;   // 最大分量盒数
    bool cornerToCorner = false;  // 最大分量是否同时触到 (0,0) 与 (1,1) 角
    double maxBoxWidth = 0;
};

// 在 [s0,s1]×[t0,t1] 上对 g 做区间排除 + 细分到 tol，统计保留盒及其连通性
LocusReport traceLocus(const BiPoly& g, double s0, double s1, double t0, double t1, double tol);

// 与 bench_ssi 的 cover() 同口径的自适应二分（按较长边分裂），仅计数
struct LocusCount { long long excluded = 0, kept = 0; };
LocusCount countAdaptive(const BiPoly& g, double s0, double s1, double t0, double t1, double tol);

} // namespace nurbs
