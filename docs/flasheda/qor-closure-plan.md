# FlashEDA OpenROAD 质量收敛（QoR Closure）专项演进计划：结合 Fusion Redesign 缩小与闭源商业 EDA 的线长、过孔与时序差距

> **状态**：Draft（Doc PR）  
> **日期**：2026-12-06  
> **代码基线**：`master` @ `6b694a3b38`（含 PR #66 多核扩展与 PR #67 BonnRoute / RTL-to-GDS 速度与 QoR 里程碑）；联动规划中的 Fusion 架构 RFC（PR #68）与 Phase 1–4 叠栈实现（PR #69–#72）及 BonnRoute P1 路线。  
> **目标读者**：负责 `gpl`、`dpl`、`rsz`、`cts`、`syn`、`est`、`grt`、`drt` 与 `fusion` 演进的引擎工程师与评测负责人。

---

## 1. 背景：速度已追平/反超，当前核心矛盾转向 QoR 收敛

经过 2026 年 11 月至 12 月的多轮工程与算法优化（PR #2–#67），FlashEDA OpenROAD 在**运行耗时**上已经相对纯上游实现了跨越式提速，并在多数口径下追平甚至大幅领先 2026-11-16 实测的闭源商业工具 **Cadence Innovus 23.14-s088_1**。

然而，把最新优化版 OpenROAD（PR #66 + PR #67）与 2026-11-16 同源冻结网表（`test/jpeg_sky130hd` 与 `test/ibex_sky130hd`）上的 Innovus 实测记录逐项对拍后，可以看到一个清晰的结构性分化：

- **速度与规则清洁度（OpenROAD 已占优或持平）**：BonnRoute (`r11`, 8T) 首次详细布线已压到 `jpeg` **38.44 s** / `ibex` **35.62 s**，含 pin access、全局布线和多轮天线 ECO 修到 0 违例的完整路由总耗时仅 **75.76 s / 57.96 s**；全流程墙钟比 Innovus 首轮有效阶段快 **2.3×–5×**，原生 DRC 与最终天线违例均为 **0**。
- **版图质量与时序收敛（仍存在显著代差）**：在相同 die/core 几何下，OpenROAD 最终单元面积比 Innovus 大 **14%–24.5%**，信号线长长 **30%–42%**，信号过孔多 **10%–13%**；`jpeg_sky130hd` 的 Setup WNS 仍停留在 **-0.266 ns**（Hold **-0.038 ns**），尚未像 Innovus 那样拉正到 **+0.334 ns**（Hold **+1.090 ns**）。

本计划立足实测证据与仓库真实代码，分析差距为何集中在 **Placement/preCTS + CTS/数据优化**，并给出**结合 Fusion Redesign（PR #68–#72）与 BonnRoute P1** 逐项缩小线长、过孔、面积和时序差距的可落地工程路线图与量化验收门禁。

---

## 2. 实测基线对拍与口径边界

> **口径说明**：Innovus 实测采用 4 线程、Basic CapTable + LEF RC、未执行后布线天线 ECO；OpenROAD 12-06 实测以 8 线程（AMD EPYC Zen4）为主（PR #66 另含 `ibex` 4 线程同核数实测）、OpenRCX 3D 提取、含多轮完整天线 ECO 至 0 违例。两侧布局器、优化器、PG、RC 模型不同，下表反映**同输入网表与约束下的端到端原生实现差距**，不作为同 checkpoint 单引擎速度比。

### 2.1 `jpeg_sky130hd`（8.000 ns，初始映射实例 45,633，die 1500×1500 µm）

| 指标 | Innovus 23.14 (4T, 11-16) | 纯上游 OpenROAD `a6e7f507` (4T, 11-16) | 优化版默认 FlexDR `r9c` (8T, 12-06) | 优化版 BonnRoute `r11` (8T, 12-06) | 当前差距（`r11` vs Innovus） |
|---|---:|---:|---:|---:|---|
| 全流程墙钟（不含综合） | **690.79 s**（首轮有效）<br>838.71 s（含恢复） | 717.50 s | **202.51 s** | ~120–141 s¹ | **OpenROAD 快 ~4.9–5.7×** |
| 路由阶段墙钟 | **130.78 s**（`routeDesign`） | 首次 DR 271.71 s<br>全 6 次 DR 522.48 s | DR 累计 135.38 s | **DR1 38.44 s**<br>全路由含 ECO **75.76 s** | **OpenROAD 明显更快** |
| 逻辑单元数（初始 45,633） | **44,472（-1,161）** | 47,335（+1,702） | ~47.3k | ~47.3k | **多 ~2,863 个单元（+6.4%）** |
| 90% 单元（P5–P95）包络面积 | **1.06 mm²** | 1.59 mm² | ~1.59 mm² | ~1.59 mm² | **摊开面积大 +50.0%** |
| 标准单元面积（µm²） | **443,962** | ~506,387 | ~506k | ~506k | **大 +14.1%** |
| 信号+时钟线长（µm） | **1,358,289** | 1,890,394 | 1,914,610 | 1,926,661 | **长 +41.8%** |
| 信号过孔数 | **289,051** | 319,561 | 319,152 | 325,879 | **多 +12.7%（+36,828）** |
| 时钟偏斜 Skew（ns） | **0.108** | — | — | 0.260 | **大 2.4×** |
| Setup WNS / TNS（ns） | **+0.334 / 0.000** | -0.350 / -8.864 | -0.512 / -10.42 | -0.266 / -3.76 | **差 ~600 ps（未翻正）** |
| Hold WNS（ns） | **+1.090** | -0.004 | — | -0.038 | **残留轻微 Hold 违例** |
| 原生 DRC / 天线违例 | 0 / 3 pin | 0 / 1 pin | **0 / 0** | **0 / 0**（404 diodes） | **OpenROAD 更干净** |
| 峰值 RSS（GiB） | 4.32 | 3.45 | — | 4.85（含 RCX+STA） | 同量级（+0.53 GiB） |

### 2.2 `ibex_sky130hd`（15.155 ns，初始映射实例 15,695，die 800×800 µm）

| 指标 | Innovus 23.14 (4T, 11-16) | 纯上游 OpenROAD `a6e7f507` (4T, 11-16) | 优化版默认 FlexDR `r9c` (8T, 12-06) | 优化版 BonnRoute `r11` (8T, 12-06) | 当前差距（`r11` vs Innovus） |
|---|---:|---:|---:|---:|---|
| 全流程墙钟（不含综合） | **374.73 s**（首轮有效）<br>711.61 s（含恢复） | 497.62 s | **153.93 s** | **4T 实测 163.1 s**（#66）<br>8T 约 ~98–112 s | **同 4T 快 2.3×，8T 快 ~3.5×** |
| 路由阶段墙钟 | **54.96 s**（`routeDesign`） | 首次 DR 251.81 s<br>全 5 次 DR 396.28 s | DR 累计 114.77 s | **DR1 35.62 s**<br>全路由含 ECO **57.96 s** | **DR1 快，全段含 ECO 持平** |
| 逻辑单元数（初始 15,695） | **14,977（-718）** | 16,305（+610） | ~16.3k | ~16.3k | **多 ~1,328 个单元（+8.9%）** |
| 90% 单元（P5–P95）包络面积 | **0.350 mm²** | 0.489 mm² | ~0.489 mm² | ~0.489 mm² | **摊开面积大 +39.7%** |
| 标准单元面积（µm²） | **125,273** | ~155,916 | ~156k | ~156k | **大 +24.5%** |
| 信号+时钟线长（µm） | **766,581** | 975,862 | 983,534 | 994,597 | **长 +29.7%** |
| 信号过孔数 | **122,528** | 134,532 | 133,990 | 137,158 | **多 +11.9%（+14,630）** |
| Setup WNS / TNS（ns） | **-0.748 / -5.513**² | -0.791 / -6.666 | -1.001 / -9.76 | -0.802 / -7.32 | reg2reg 差距待对齐 |
| Hold WNS（ns） | **+0.816** | +0.462 | — | +0.316 | 均通过 |
| 原生 DRC / 天线违例 | 0 / 2 pin | **0 / 0** | **0 / 0** | **0 / 0**（158 diodes） | **OpenROAD 更干净** |
| 峰值 RSS（GiB） | 2.99 | 1.48 | — | **2.70**（含 RCX+STA） | **OpenROAD 更低** |

> **注**：  
> 1. `r11` 基准从 `dpl` 后 checkpoint 起跑路由；全流程耗时参考 PR #66 `scale_opt` 实测（`jpeg` 141.1 s / `ibex` 112.3 s @ 8T，叠加 PR #67 后路由再省 15–25 s）。  
> 2. Innovus `ibex` 的 **reg2reg WNS 已翻正为 +0.013 ns（TNS 0）**，13 条违例路径全在 IO 输出路径（`instr_addr_o[*]`）。

---

## 3. 根因拆解：为何 `Placement/preCTS + CTS/数据优化` 决定了 PPA 代差

对比 Innovus 执行脚本（`place_design` → `optDesign -preCTS` → `clock_opt_design` → `routeDesign`）与 OpenROAD `test/flow.tcl`，五大结构性差距清晰可见：

### 3.1 低利用率下的“人造填充海”强制摊平（贡献约 60%–70% 的线长差）
- **Innovus 行为**：`setPlaceMode -place_global_max_density 0.5` 是**局部密度上限（cap）**。在 20% 整体利用率的 core 中，GigaPlace 允许关联逻辑锥自然聚拢成 0.40–0.50 密度的紧凑岛屿（JPEG 90% 单元包络仅 **1.06 mm²**，Ibex **0.350 mm²**）。
- **OpenROAD 现状**：在 `src/gpl/src/nesterovBase.cpp`（`NesterovBase::initFillerGCells()`）中：
  ```cpp
  movableArea_ = whiteSpaceArea_ * targetDensity_;
  totalFillerArea_ = movableArea_ - nesterovInstanceArea;
  ```
  当真实利用率为 20%、`targetDensity_ = 0.5` 时，`gpl` 会向整个 core 注入 **占 die 面积 30% 的可移动虚拟 filler GCells**，静电力将真实标准单元均匀推散至 **1.59 mm²（JPEG，+50%）** 和 **0.489 mm²（Ibex，+40%）**。2D 平面线性尺度直接放大 $\sqrt{1.5} \approx 1.225\times$，进路由器前线长就已落后三成。

### 3.2 物理优化“只增不减”，缺少面积回收与局部物理重综合（贡献大部分面积差与 ~50% 过孔差）
- **Innovus 行为**：`optDesign -preCTS` 在修复 DRV/Setup 的同时激进执行 downsizing、冗余缓冲删除、引脚交换与局部逻辑重构，JPEG 逻辑单元从 45,633 **净减至 44,472（-1,161）**，Ibex 从 15,695 **净减至 14,977（-718）**。
- **OpenROAD 现状**：`test/flow.tcl` 仅顺序调用 `repair_design` + `repair_timing -skip_gate_cloning`，**不执行 `recover_power` / 面积回收，也不调用 `src/syn` 做物理重构**，逻辑单元反增至 **47,335（JPEG） / 16,305（Ibex）**。仅多余的 2,863 个单元（JPEG）就会带来 1–1.5 万个额外引脚连接，直接转化为 **1.5–2 万个多余过孔**（占总过孔差距 36,828 的一半左右）。

### 3.3 `rsz` 缺少物理搬移（Cell Relocation）一等算子
- 核查 `src/rsz/src/move/`，现有移动生成器覆盖 `Buffer`、`Unbuffer`、`SizeUp`、`SizeDownFanout`、`Clone`、`SplitLoad`、`SwapPins`、`VtSwap`、`RebufferMt`、`Reroute`，但**缺少将关键路径或高拉扯单元向连接重心搬移并即时合法化的 `RelocateCell` 算子**。

### 3.4 CTS 与数据优化割裂：缺少 CCD 有用偏斜闭环与 Post-CTS 深度修复
- **Innovus 行为**：`clock_opt_design` 在 `preCTS`（WNS `-0.109 ns`，DRV 全 0）基础上同步做 **CCOpt Useful Skew + Post-CTS 数据路径联合优化**，时钟偏斜压到 **0.108 ns**，出 CTS 时 Setup WNS 已直接翻正到 **+0.025 ns（TNS 0，0 违例）**。
- **OpenROAD 现状**：`test/flow.tcl` 中 `clock_tree_synthesis` 仅花 ~0.7 s 建纯几何零偏斜平衡树（实际偏斜 0.260 ns），既未将 `src/rsz/src/SkewBudget.hh` 中已有的两阶段 `rsz::SkewLPSolver` 与 `TritonCTS` 闭环，也在 `repair_timing` 后残留未清零的 `slew`/`cap` DRV。

### 3.5 布线前后脱节：无 RC 自动标定，且缺少 Post-Route 时序/Hold Co-ECO
- 布线前 `est` 近似寄生与布线后 `OpenRCX` 存在明显相关性偏差（miscorrelation），导致布前修复在布后跳变；
- `detailed_route` 结束后流程直接收尾，残留的几十至几百 ps Setup/Hold 违例（如 JPEG `-0.266 ns` / `-0.038 ns`）没有任何 Post-Route 增量修补机会。

---

## 4. 融合架构全景：衔接 `master`、Fusion Redesign（PR #68–#72）与 BonnRoute P1

```mermaid
flowchart TD
    RTL["映射网表 / RTL (ODB)"] --> W1A["W1-A: gpl 软上限紧致密度势 + CongestionGrid / PA 梯度"]
    W1A --> W2A["W2-A: Pre-CTS 增量物理重构 (src/syn PhysicalContext + FusionStore)"]
    W2A --> W1B["W1-B & W2-B: Pre-CTS Fusion 优化闭环 (DRV清零 + Sizing + RelocateCell + SwapPins + Area Recovery)"]
    W1B --> W5A["W5-A: CoW CheckpointManager 低开销多配置分支择优 (PR #72)"]
    W5A --> W3A["W3-A: rsz::SkewLPSolver 求解 Useful Skew"]
    W3A --> W3B["W3-B: TritonCTS 3D (x,y,skew) 聚类建树 (cts::SinkSkewSchedule, PR #70)"]
    W3B --> W3C["W3-C: Post-CTS Fusion 联合 Setup/Hold/Area 优化 (传播时钟 + Tier-1 标定寄生)"]
    W3C --> W4A["W4-A: BonnRoute GR + P1-B 原生天线跳层 -> TrackAssigner (PR #71) 轨道平滑"]
    W4A --> W4B["W4-B: BonnRoute DR (PR #67 + layer_blocked_track_costs) + P1-A O(1) L/Z Pattern 快车道"]
    W4B --> W4C["W4-C: OpenRCX Tier-3 标定 (ParasiticCalibrator) + Post-Route Patch Co-ECO (BrPatchEco)"]
    W4C --> SIGN["最终指标对拍与同起点对齐评测 (W5-B)"]
```

### 4.1 资产盘点：已有基础 vs 本计划新增工作

| 能力模块 | 所在代码/PR | 当前状态 | 本计划需补齐的临门一脚 |
|---|---|---|---|
| 多核扩展 + BonnRoute GR/DR 速度与 QoR 基础 | `master` (PR #66, #67) | **已合入** | 接入 `layer_blocked_track_costs` 调优、P1-A 快车道、P1-B 原生天线跳层 |
| `dbDeltaBus` + `FusionStore` + `FusionTx` + `dpl::legalizeLocalWindow` + `est::FusionParasiticsAdapter` | PR #69 | **已实现（待合入）** | 接入真实 `jpeg`/`ibex` 全流程主循环 |
| `CongestionGrid` + `UnifiedMoveEvaluator` + `syn::PhysicalContext` + `cts::SinkSkewSchedule` | PR #70 | **已实现（待合入）** | `CongestionGrid` 注入 `gpl` 梯度；`UnifiedMoveEvaluator` 增加 `RelocateCell`/面积回收；`syn` 接入增量重映射；`SkewLPSolver` 接成 CCD 闭环 |
| `PinAccessRiskModel` + `TrackAssigner` + `PatchEcoCoordinator` + `BrPatchEco` + `est::ParasiticCalibrator` | PR #71 | **已实现（待合入）** | `TrackAssigner` 挂入 GR→DR 真实链路；`PatchEcoCoordinator` 扩展支持 Post-Route Setup/Hold/DRV 触发；`ParasiticCalibrator` 对接实测 OpenRCX |
| CoW `CheckpointManager` + `SurrogateModel` + `ParetoExplorer` | PR #72 | **已实现（待合入）** | 在 Pre-CTS 接入 2–3 组 `(密度上限, 偏斜权重)` 低开销探索 |
| `rsz::SkewLPSolver` + `rsz::RecoverPower` + `rsz` 全部基础 move | `master` (`src/rsz/src/`) | **已合入** | 纳入 `"FUSION"` 统一策略，打通 Pre-CTS / Post-CTS / Post-Route 三阶段编排 |

---

## 5. 五大专项工程计划（Workstreams W1–W5）

### W1：线长破局 —— 紧致布局与物理搬移（主攻线长 -25% ~ -35%）

#### W1-A：`gpl` 软上限密度势 + 拥塞/PA 连续梯度接入
- **目标文件**：`src/gpl/src/nesterovBase.{h,cpp}`、`src/gpl/src/nesterovPlace.{h,cpp}`、`src/gpl/src/densityGradient.cpp`、`src/gpl/src/routeBase.{h,cpp}`、`src/gpl/src/replace.{i,tcl}`。
- **核心设计**：
  1. **单边软上限密度模式（`-max_density_cap` / `density_cap_mode`）**：针对低利用率大 die（如 core 利用率 $< 0.45$），不再用全屏虚拟 filler 强行把所有 bin 填满到 `targetDensity_`。改为：
     - 缩减或关闭低利用率填充海（仅保留边界/宏周边必要虚拟阻挡，或将有效计算密度上限 $\rho_{\max}$ 设为 `max(0.55, util + 0.25)` 并引入单边超限电荷 $\rho_{\text{eff}}(b) = \max(0, \rho_{\text{inst}}(b) - \rho_{\max})$ 驱动泊松 FFT）；
     - 同步配合微弱的 IO/重心正则势，避免所有单元坍缩至单角并保持 IO 路径短直。
  2. **接入 `CongestionGrid` 与 `PinAccessRiskModel` 连续势场**：在 `gpl` 迭代中定期刷新 PR #70 `CongestionGrid` 与 PR #71 `PinAccessRiskModel`，将局部 RUDY 溢出势与引脚互挡风险作为平滑膨胀权重注入 bin 目标密度（替代粗粒度的离散 `RouteBase` 回退），在“把版图收紧”的同时严防局部拥塞爆炸。
- **预期收益**：将 `jpeg` 90% 单元包络从 **1.59 mm² 压至 ~1.05–1.15 mm²**，`ibex` 从 **0.489 mm² 压至 ~0.35–0.39 mm²**；进布线前 HPWL 与最终信号线长预计直接下降 **20%–30%**。
- **开关与回退**：通过 `global_placement -compact_density_cap <float>` opt-in 启用，默认行为保持 100% 向后兼容。

#### W1-B：`UnifiedMoveEvaluator` 补齐物理搬移与引脚交换
- **目标文件**：`src/fusion/include/fusion/UnifiedMoveEvaluator.h`、`src/rsz/src/move/`（新增 `RelocateCellGenerator.{hh,cc}` / `RelocateCellCandidate.{hh,cc}`）、`src/rsz/src/policy/`（`FusionSetupPolicy`）。
- **核心设计**：
  - 在嵌套 `FusionTx` 内新增 **物理重心搬移算子 `RelocateCell`**（将关键路径或超长网驱动/负载单元向加权引脚重心或关键扇出中位点移动，实时调用 `dpl::legalizeLocalWindow` 合法化，并用 `est::FusionParasiticsAdapter` 增量更新 STA）；
  - 与现有 `SwapPinsGenerator`（等价输入引脚交换，消交叉降线长与过孔）统一纳入 $\Delta J$ 代价函数：
    $$\Delta J = w_{\text{wns}}\Delta\text{WNS} + w_{\text{tns}}\Delta\text{TNS} + w_{\text{wl}}\Delta\text{WL} + w_{\text{area}}\Delta\text{Area} + \lambda_{\text{cong}}\Delta\Phi_{\text{cong}} + \lambda_{\text{pa}}\Delta\Phi_{\text{pa}}$$
  - 任何破坏局部合法化、恶化 WNS 超出守卫阈值或拉爆 `PinAccessRiskModel` 的候选 move 在 `FusionTx` 内零残留自动回滚。

---

### W2：面积与过孔源头压缩 —— 面积回收、物理重映射与 PA 前移（主攻面积 -10% ~ -18%，过孔 -8% ~ -12%）

#### W2-A：Pre-CTS / Post-CTS 激进面积回收（Area Recovery）
- **目标文件**：`src/rsz/src/RecoverPower.{hh,cc}`、`src/rsz/src/Optimizer.{hh,cc}`、`src/rsz/src/RepairDesign.{hh,cc}`、`src/rsz/src/move/{Unbuffer,SizeDownFanout}*`。
- **核心设计**：
  1. 在 `repair_design` 阶段引入**拥塞/线长感知缓冲阈值**，避免在紧致布局下过度插 buffer；
  2. 在 `repair_timing`（Pre-CTS 与 Post-CTS 末尾）默认串接一轮基于 `FusionStore` + `FusionParasiticsAdapter` 的 **全芯片正余量面积回收 Pass**：
     - 对 `slack > recovery_margin`（如 `0.15 * period`）的逻辑单元按扇出/面积降序尝试 `Unbuffer`（移除多余缓冲/反相器对）与 `SizeDownFanout`（安全降驱动尺寸）；
     - 利用 `FusionTx` 增量 STA 验真，保证不引入新 DRV 且不把任何正余量路径拉负。
  3. 放开 `test/flow.tcl` 中的 `-skip_gate_cloning`，在高扇出关键网允许受控克隆以替代笨重的多级大尺寸 buffer 树。

#### W2-B：`src/syn` Pre-CTS 轻量增量物理重构（Incremental Physical Remap）
- **目标文件**：`src/syn/include/syn/PhysicalContext.h`、`src/syn/src/flow/physical_context.cc`、`src/syn/src/flow/combinational_mapper_npn.{h,cc}`、`src/syn/src/flow/acd_resynth.{h,cc}`。
- **核心设计**：
  - 依托 PR #70 已实现的 `annotateFromFusionStore()` 和 `computePhysicalCutCost()`，在 `gpl` 初布之后抽取 **Top-K 负余量锥 + Top-M 高拥塞/高引脚密度区域** 的组合逻辑子图（而非全芯片重综合，控制耗时在 2–5 s 内）；
  - 在局部子图上运行拥塞/负载感知 NPN 重映射与冗余逻辑化简，写回 ODB 后通过 `dpl::legalizeLocalWindow` 局部合法化。
- **预期收益**：将 `jpeg` 逻辑单元数从 **~47.3k 压回 44.5k–45.5k**，`ibex` 从 **~16.3k 压回 15.0k–15.5k**，从源头减少 1–2 万个过孔。

#### W2-C：`PinAccessRiskModel` 前移阻断低层过孔爆炸
- 在 `UnifiedMoveEvaluator` 与 `dpl::OptMirror` 阶段启用 PR #71 的 `PinAccessRiskModel`（`lambda_pa > 0`），通过单元镜像翻转（`MY`/`MX`）和微位移消除相邻标准单元 `li1`/`met1` 引脚互挡，减少详细布线被迫跳层打孔。

---

### W3：时序收敛核心 —— 三阶段 CCD 并发时钟与数据优化（主攻 JPEG WNS 翻正、Hold 0 违例）

- **目标文件**：`src/rsz/src/SkewBudget.{hh,cc}`、`src/rsz/src/Optimizer.{hh,cc}`、`src/cts/include/cts/SinkSkewSchedule.h`、`src/cts/src/{TritonCTS,SinkClustering,HTreeBuilder,LatencyBalancer}.cpp`、`src/rsz/src/RepairHold.{hh,cc}`。
- **核心设计（复刻 Innovus `clock_opt_design` 精髓）**：
  1. **阶段 1 — Pre-CTS DRV 清零 + Useful Skew LP 求解**：
     - 强制 `repair_design` + Pre-CTS Fusion 优化把 `max_slew` / `max_cap` 违例清零（消除估算失真）；
     - 调用 `rsz::SkewLPSolver`（`max_skew` 默认 150–200 ps，保留 `preserve-hold` 约束，避免引发不可修的 Hold 违例），写出每个寄存器的 `useful_skew_target` 属性到 ODB，并把目标偏斜同步进 `cts::SinkSkewSchedule`。
  2. **阶段 2 — 3D `(x, y, skew)` 感知 CTS 与低偏斜时钟树**：
     - `TritonCTS` 读取 `useful_skew_target`，在 `SinkClustering` 中按三维空间+偏斜距离聚类；
     - 扩充 SKY130 HD 时钟缓冲器/反相器清单（由单一种类扩充为多驱动档位 `clkbuf_1/2/4/8/16` + `clkinv_*`，并配置首选高层布线 `met3–met5`），将非有用偏斜组的固有时钟偏斜从 **0.260 ns 压至 ≤ 0.12 ns**。
  3. **阶段 3 — Post-CTS 传播时钟 Fusion 联合优化（Setup + Hold + Area）**：
     - 立即切到真实传播时钟（`set_propagated_clock [all_clocks]`），调用 `rsz::Optimizer` `"FUSION"` 策略跑一轮 Setup 优化（含 `SizeUp`、`Rebuffer`、`Clone`、`RelocateCell`、`SwapPins`）；
     - 紧接调用 `RepairHold`（batch 模式，已在 PR #62 加速）把所有 Hold 负余量清零并留 ≥ +50 ps 裕量；
     - 收尾跑一轮轻量 Area Recovery 回收多余尺寸。

---

### W4：布线前-中-后联动 —— 过孔、天线与 Post-Route 时序收尾

#### W4-A：GR → TrackAssigner → BonnRoute DR 衔接与过孔/天线专项
- **目标文件**：`src/fusion/src/TrackAssigner.cpp`、`src/grt/src/cugr/src/BonnRoute.{h,cpp}`、`src/drt/src/br/{BonnRouteDRParams.h,BrCore.cpp,BrPostProcess.cpp}`。
- **核心设计**：
  1. **接入 PR #71 `TrackAssigner`**：在 BonnRoute GR 之后、BonnRoute DR 之前运行面板级轨道分配，最小化跨层换层（降低 via）与并行走线串扰（PRL × Miller 窗口），并将 Tier-2 电容回写 `FusionStore`。
  2. **启用/调优 `layer_blocked_track_costs`（PR #67 消融已验证 -2.1% 过孔）**：与 `W1` 紧致布局联合验证后转默认开启。
  3. **衔接 BonnRoute P1 路线**：
     - **P1-B 原生天线跳层**：在 GR/DR 联合中原生识别高天线比长线并提前在安全层跳层，目标把 `jpeg`/`ibex` 事后天线二极管数再砍 **≥ 50%**（从 404/158 压到 < 200/< 80），同时省掉 1–2 轮事后天线 ECO 重布；
     - **P1-A O(1) L/Z Pattern 快车道**：持续压缩 DR 核心耗时，为 W1–W3 增加的物理优化留出充足的墙钟预算。

#### W4-B：Tier 0–3 自动寄生标定 + Post-Route 轻量 Fusion Co-ECO
- **目标文件**：`src/est/src/ParasiticCalibrator.cpp`、`src/fusion/src/PatchEcoCoordinator.cpp`、`src/drt/src/br/BrPatchEco.h`。
- **核心设计**：
  1. **RC 自标定闭环**：把 `est::ParasiticCalibrator` 接入真实 `extract_parasitics`（OpenRCX）与 GR/TrackAssign 中间态，按层自动拟合线阻/线容/过孔电阻比例因子，消除 preCTS/postCTS 与 postRoute 之间 100–250 ps 的时序跳变。
  2. **Post-Route 轻量 Setup/Hold/DRV Co-ECO**：
     - 在 `BonnRouteDR` + 天线修完后，若 `OpenRCX + STA` 仍有 Setup/Hold/Slew 违例（例如 `jpeg` 残余 `-0.10 ~ -0.25 ns` 或 Hold `-0.038 ns`），触发最多 2 轮受限 **Patch Co-ECO**：
     - 优先做**原位换驱动/换 VT（in-place footprint-compatible sizing）**（零布局扰动、仅需重算相邻 net），次选 `PatchEcoCoordinator` ±2 site 微位移 + `dpl::legalizeLocalWindow` + `BrPatchEco` 局部增量重布线（利用 BonnRoute `incremental_resident=1`，单轮耗时控制在 **5–12 s**）。

---

### W5：速度红利换 PPA 与“同起点”严格对齐评测

#### W5-A：基于 CoW `CheckpointManager` 的 Pre-CTS 多配置探索
- **目标文件**：`src/fusion/src/{CheckpointManager,ParetoExplorer,SurrogateModel}.cpp`。
- 利用我们相对 Innovus **3×–5× 的速度红利**，在 `gpl` 前/后以 PR #72 的页级 CoW 快照（实测 `0.016 ms/分支`、99.6% 内存共享）并发探索 2–3 组 `(max_density_cap, skew_weight, recovery_margin)` 候选，由 `SurrogateModel` + 轻量 `est` 评估挑出 `(WNS, WL, Via)` Pareto 最优分支进入 CTS 与布线。

#### W5-B：建立“同起点 + 同评分器”的公平对齐基准（消除口径争议）
- **实验一（纯路由引擎对齐）**：直接读取 11-16 已归档的 Innovus `cts.def` + 网表 + SDC，以相同 **4 线程** 运行优化版 OpenROAD（`openroad-r11` + W4），最终与 Innovus `final.def` 一同送入**同一套 OpenRCX + OpenSTA（及 PrimeTime）**评分，得出无争议的纯路由速度与线长/过孔/时序比。
- **实验二（端到端全流程对齐）**：在固定 4 线程与 8 线程下，以相同输入网表、相同 die/IO/时钟约束，连续做 ABBA 交替评测，统一汇报墙钟、峰值 RSS、单元数、面积、线长、过孔、Setup/Hold WNS & TNS、原生 DRC、天线与确定性哈希。

---

## 6. 分阶段里程碑与量化验收门禁（M0 → M4）

### 6.1 推进节奏与验收门槛

| 里程碑 | 包含工作项 | `jpeg_sky130hd` 量化目标 | `ibex_sky130hd` 量化目标 | 耗时与工程红线 |
|---|---|---|---|---|
| **M0（基线对齐）** | W5-B 对齐脚本 + 合入 PR #69–#72 底座 | 产出同 CTS 起点 & 端到端统一 JSON 报表 | 同左 | 全部 C++ 单测通过，默认流程 0 行为变化 |
| **M1（紧致布局破局）** | W1-A（`gpl` 软上限密度势 + 拥塞/PA 势场） | 90% 包络 ≤ **1.20 mm²**<br>线长 ≤ **1.55M µm**（降 ≥ 19%）<br>过孔 ≤ **305k** | 90% 包络 ≤ **0.39 mm²**<br>线长 ≤ **840k µm**（降 ≥ 15%）<br>过孔 ≤ **130k** | 全流程 8T ≤ **150 s**（JPEG）/ **115 s**（Ibex）；DRC=0, ANT=0 |
| **M2（面积回收 + 搬移）** | W1-B（`RelocateCell`/`SwapPins`）+ W2-A（Area Recovery）+ W2-C（PA 前移） | 单元数 ≤ **45,500**，面积 ≤ **465k µm²**<br>线长 ≤ **1.45M µm**（差距 < 7%）<br>过孔 ≤ **298k**（差距 < 3.5%） | 单元数 ≤ **15,500**，面积 ≤ **138k µm²**<br>线长 ≤ **800k µm**（差距 < 4.5%）<br>过孔 ≤ **126k**（差距 < 3%） | 全流程 8T ≤ **175 s**（JPEG）/ **130 s**（Ibex）；100% 重复确定性 |
| **M3（CCD 时序收敛）** | W3（`SkewLPSolver` ↔ `TritonCTS` 3D ↔ Post-CTS Fusion Setup/Hold） | **Setup WNS ≥ +0.05 ns（TNS = 0）**<br>**Hold WNS ≥ +0.05 ns**<br>Skew ≤ **0.13 ns**，DRV = 0 | **reg2reg Setup WNS ≥ 0.00 ns**<br>All-path WNS ≥ **-0.75 ns**<br>Hold WNS ≥ **+0.30 ns** | 全流程 8T ≤ **200 s**（JPEG）/ **145 s**（Ibex）；仍比 Innovus 快 **≥ 2.5×** |
| **M4（全链路收口）** | W2-B（`syn` 局部重映射）+ W4（`TrackAssigner` + RC 标定 + P1-B 天线跳层 + Post-Route Co-ECO）+ W5-A | 面积 ≤ **450k µm²**<br>线长 ≤ **1.38M µm**（基本持平 Innovus）<br>过孔 ≤ **292k**（基本持平）<br>**Setup WNS ≥ +0.20 ns，Hold ≥ +0.10 ns**<br>Diodes ≤ **150**，DRC=0, ANT=0 | 面积 ≤ **130k µm²**<br>线长 ≤ **775k µm**（基本持平）<br>过孔 ≤ **124k**（基本持平）<br>reg2reg WNS ≥ **+0.01 ns**<br>Diodes ≤ **70**，DRC=0, ANT=0 | 全流程 8T ≤ **220 s**（JPEG）/ **160 s**（Ibex）；4T 仍显著快于 Innovus；扩展至 `aes_asap7` / `aes_nangate45` / `ariane133` 4+ 设计回归全绿 |

### 6.2 强制工程门禁（每阶段合并前必过）

1. **零规则退化**：最终原生 DRC = 0、最终天线违例 = 0、`check_placement -verbose` 通过、未修改基线 `drt::check_drc` 独立复核无新增违例。
2. **100% 重复确定性**：`1T` 与 `NT` 同配置两次连续运行（ABBA）的最终网表/线长/过孔/时序指标逐项一致（0 非时间/内存 diff）。
3. **跨工艺泛化校验**：除 SKY130 HD（`jpeg`、`ibex`）外，每个里程碑必须在 `aes_asap7`（先进节点无天线/高通孔电阻）与 `aes_nangate45`（高密度高拥塞）上验证无速度与 QoR 退化，防止针对单一工艺过拟合。
4. **速度预算硬约束**：允许用部分速度余量换取 QoR 质变，但每个阶段新增耗时必须受控（总计不超过 +80 s @ 8T），确保端到端全流程仍保持对 Innovus **2.5× 以上**的速度优势。

---

## 7. 风险分析与缓解策略

| 风险 | 表现与后果 | 缓解措施 |
|---|---|---|
| **紧致布局引发局部拥塞或 DR 崩溃** | `gpl` 收紧包络后局部密度过高，导致 BonnRoute DR 绕线飙升或耗时反弹 | 软上限 $\rho_{\max}$ 不超过 `0.65`，并强制联动 `CongestionGrid` + `PinAccessRiskModel` 势场；通过 `aes_nangate45` 高拥塞用例作为拥塞看门狗 |
| **Useful Skew 诱发不可修 Hold 违例** | 激进借用偏斜导致短路径 Hold 违例暴增、插大量 Hold buffer 反蚀面积与线长 | `SkewLPSolver` 强制启用 `preserve-hold` 语义并限制 `max_skew ≤ 150–200 ps`；Post-CTS 立即执行 batch `RepairHold` 校验 buffer 增量上限 |
| **多阶段优化叠加导致墙钟失控** | 物理重映射 + 搬移 + 面积回收 + Post-Route ECO 累计耗时吞噬既有提速成果 | 所有内循环强制走 `FusionStore` + `est::FusionParasiticsAdapter` 增量路径（禁全芯片重载）；局部重构仅限 Top-K 锥；同步推进 BonnRoute P1-A/P1-B 对冲耗时 |
| **不同 RC 模型造成虚假收敛** | OpenROAD 内部 `est` 显示 WNS 翻正，但 OpenRCX / 商业签核提取下仍为负 | M3 起强制所有报告使用 **OpenRCX 3D 提取 + STA** 口径，并用 W4-B `ParasiticCalibrator` 缩小 `est` 与 `OpenRCX` 误差至 < 5% |
| **与默认流程或上游 `src/sta/` 产生冲突** | 改动影响现有回归测试或增加维护成本 | 所有新能力严格遵守零侵入 `src/sta/` 原则，默认通过显式 flag/policy（如 `"FUSION"`、`-compact_density_cap`）opt-in，经多设计 ABBA 验收后再择机转默认 |
