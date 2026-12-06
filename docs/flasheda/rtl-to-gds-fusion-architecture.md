# FlashEDA 下一代 RTL-to-GDSII 融合架构设计（RFC）

> **状态**：Architecture RFC（设计提案，不修改代码行为）  
> **仓库基线**：`china-qijizhifeng/OpenROAD` `master` @ `1eea6049`（2026-12-06，已合入 PR #11–#66）  
> **目标路径**：`docs/flasheda/rtl-to-gds-fusion-architecture.md`  
> **关联文档**：[gpl-soa.md](gpl-soa.md) · [optimization-handoff.md](optimization-handoff.md) · [constraint-local-placement.md](constraint-local-placement.md) · [soa-speedup-diagnosis.md](soa-speedup-diagnosis.md)

---

## 0. 背景、目标与非目标

截至基线 `1eea6049`，FlashEDA 分支已在 OpenROAD 多个单引擎上完成了高密度微架构与并行化改造：包括原生 C++ 综合引擎 `src/syn`（位并行真值表映射与 OpenMP）、`gpl` 七类实体常驻 SoA 与融合多场 FFT / SSOR-PCG 初始布局、`dpl`/`cts` 并行化、`rsz` 拉格朗日/资源共享尺寸优化（`LRSubproblem` / `ResourceSharingSizingPolicy`）与有用偏斜线性规划（`SkewLPSolver`）、`est`/`rcx` 内存直传寄生参数与脏网表增量更新、`grt`/`drt` 引入 BonnRoute 全球/详细布线、CUGR、HeLEM-GR、动态 Pin-Access 与增量布线，以及 `python/openroad/cp_sat_placement.py` 有界约束局部布局。

然而，这些改造仍运行在传统 OpenROAD 的**单向瀑布流水线**框架之内：

```text
syn (物理盲) → ifp/mpl (冻结 Macro) → pdn → gpl → dpl → rsz (多轮批处理) → cts → grt → drt → rcx/sta/psm (事后签核)
```

本文从**第一性原理**与**现代先进商业 EDA（Synopsys Fusion Compiler / Cadence Genus+Innovus iSpatial）的软件架构原理**出发，结合 `china-qijizhifeng/OpenROAD` 当前真实代码资产，给出面向下一代融合式 RTL → GDSII 引擎的细化架构设计、核心 C++ 数据底座与接口契约、四大融合求解引擎算法、异构执行与 AI 控制面，以及四阶段渐进式落地路线与验收门禁。

### 设计目标（Goals）

1. **打破阶段壁垒与前后段一致性鸿沟（Miscorrelation Gap）**：以统一增量数据脊柱与标定式多保真物理真相，将单向瀑布重构为多尺度闭环协同优化内核。
2. **复用并升维现有代码资产**：充分承接 `src/syn`、`src/odb`、`src/gpl`、`src/rsz`、`src/est`、`src/grt`/`src/drt`（BonnRoute/CUGR）已有成果，避免重写 LEF/DEF/SDC/Liberty 生态。
3. **坚持确定性并发与工程边界**：全核坚守 `1T == NT` 逐比特确定性契约；遵守仓库 `AGENTS.md` 规范，保持 `src/sta/` 上游洁净边界（优先在 `src/dbSta/`、`src/est/`、`src/rsz/` 扩展，对 `src/sta/` 的长期改动单列上游 RFC）。
4. **支撑外层大规模自动寻优**：提供毫秒级内存快照/回滚与结构化指标遥测，服务于 Agentic Harness / 贝叶斯优化 / RL 外环 PPA Pareto 探索。

### 非目标（Non-Goals）

- 不在短期内废弃 `odb::dbBlock` 或破坏现有 LEF/DEF/ODB/SDC/Liberty 读写与 Tcl/Python 兼容接口。
- 不用黑盒神经网络替代确定性合法化器、路由器或签核静态时序分析（芯片签核要求 0 DRC、100% 逻辑等价与确定性可复现）。
- 本文档不宣称尚未实测的性能加速比或 PPA 收益；所有阶段推进均须通过第 9 节定义的量化验收门禁。

---

## 1. 第一性原理与现状代码库差距审计

### 1.1 数学与物理本质：强耦合混合整数多物理场优化

从第一性原理出发，RTL → GDSII 并非串行编译流水线，而是一个**超大规模混合整数、非凸、多目标强耦合约束优化问题**：

$$
\min_{G,\; P,\; R,\; C} \; \mathcal{L}\Big(\text{Timing}(G,P,R,C),\; \text{Power}(G,P,R,C),\; \text{Area}(G,P)\Big)
$$

受限于四类硬约束：

$$
\text{s.t.}\quad
\begin{cases}
\text{Equivalence}(G,\; \text{RTL}) = \text{True} & \text{（组合/时序逻辑等价性）} \\
\text{Legal}(P) \land \text{DRC/LVS/Antenna}(P, R) = 0 & \text{（几何合法与制造规则）} \\
\text{STA}_{\text{MCMM,SI,POCV}}(G,P,R,C) \ge 0 & \text{（全场景 Setup/Hold 签核）} \\
\text{IR/EM}(P, R, \text{PDN}) \le \text{Limit} & \text{（电源完整性与电迁移）}
\end{cases}
$$

其中决策变量跨四个耦合状态空间：
- **逻辑拓扑空间 $G$**：字级数据通路（`Adc`/`Mul`/`Mux`）、布尔网络/AIG、工艺映射单元与 $V_t$、寄存器位置与位宽聚合（Retiming / MBFF）、时钟门控（ICG）。
- **几何嵌入空间 $P$**：Macro 坐标与朝向、IO 端口、标准单元坐标与镜像翻转、PDN 电源网络拓扑。
- **三维互连空间 $R$**：3D 全局布线树、金属层分配、非默认规则（NDR/加宽/屏蔽线）、轨道分配、详细几何图形与通孔堆叠。
- **时钟调度空间 $C$**：时钟树拓扑与每个寄存器的可控到达时间调度（Useful Skew schedule $t_i$）。

### 1.2 核心结构矛盾：决定权与可见度的剪刀差

传统瀑布流程之所以在先进工艺与高利用率设计上反复震荡，根本原因在于**优化自由度（Leverage）与物理可见度（Visibility）在时间轴上完全错位**：

| 阶段 | 对 PPA 的决策自由度 | 传统流程物理可见度 | 典型失真与震荡后果 |
| :--- | :--- | :--- | :--- |
| **逻辑综合（`syn`）** | 极高（架构改写、算术分解、映射、Retiming） | 极差（无芯片尺寸、Macro 位置、拥塞与互连 RC） | 综合出假关键路径；将高扇出逻辑堆入 Macro 通道或拥塞区；丢失字级位切片结构 |
| **Macro 与全局布局（`mpl`/`gpl`）** | 高（决定全局线长、拥塞场、宏通道） | 中低（Macro 冻结；拥塞靠离散回退膨胀；时序靠粗粒度截断网权） | `RouteBase` 回退重跑占 AES 55% 迭代、大设计 2.2–2.7× 迭代；`TimingBase` 与后端 `rsz` 割裂 |
| **局部优化与时钟（`dpl`/`rsz`/`cts`）** | 中（Resize、Buffer、Cloning、Useful Skew） | 中（无实时合法化位移代价、缺 Pin-Access/DR 阻塞模型） | 事后插 Buffer 挤爆局部行密度；`cts` 追求零偏斜而非协同数据路径，Post-CTS 时序跳变 |
| **布线与签核（`grt`/`drt`/`rcx`/`sta`/`psm`）** | 极低（只能局部绕线与微调 ECO） | 极高（真实 2.5D RC、串扰、DRC、Pin-Access、IR） | GR 容量达标但 DR 因局部 Pin-Access/EOL 冲突崩溃；布局期 +50ps 绕线后崩至 −300ps |

因此，先进 EDA 重构的核心原则只有一条：**在“统一增量数据脊柱 + 单一标定物理真相”之上，将物理真相尽可能前移（Shift-Left Physics），并将逻辑与布局自由度尽可能后延（Shift-Right Flexibility）。**

### 1.3 `china-qijizhifeng/OpenROAD` 现状代码基线审计表

下表基于基线 `1eea6049` 真实源码，梳理各子系统已有能力与迈向融合架构的核心结构缺口：

| 子系统 | 仓库现状（已验证代码与能力） | 当前结构性壁垒 / 缺口 | 融合架构目标定位 |
| :--- | :--- | :--- | :--- |
| **`src/syn`** | `slang` SV 展开 → 字级 IR（`syn::Graph` / `Bundle` / `ControlNet` / `Adc`/`Mul`/`Mux`/`Dff`）→ `combinational_mapper_npn`（位并行 OpenMP）→ `acd_resynth` → `export` 到 ODB | 完全物理盲；强制打平层次、丢失 Macro 实例名、不支持锁存器/ICG；映射后字级结构即丢弃，无法与原型布局闭环 | **引擎一核心**：保留字级 IR 与物理注解，接入原型布局与真实 RC 闭环，并向 `rsz` 暴露局部布尔重写原语 |
| **`src/odb`** | 权威持久化模型；具备嵌套事务日志 `dbJournal`/`dbJournalLog`（已保存/恢复 `InstAccessPoints`）与 `dbBlockCallBackObj`；零分配 `defout`、缓冲 `gdsout` | AoS 指针跳转；各引擎各自注册 ad-hoc `OdbCallBack` 维护影子缓存（易漏同步，如 `gpl` 约 10 处手工置脏）；缺少统一结构化 `DeltaBus` 与零拷贝内存快照 | **数据脊柱权威基座**：与 `FusionStore` SoA 视图桥接；统一 `DeltaBus` 变更流；扩展 `dbJournal` 为跨引擎 `FusionTx` |
| **`src/gpl`** | 7 类实体常驻 SoA（`soaStorage.h` / `placementColumns.h`）、CSR 邻接、确定性并行 FFT/scatter/gather、SSOR-PCG `InitialPlace`、内置 `mbff`/`clockBase`/`powerBase`/`ioPinBase` | `TimingBase` 仅在离散 overflow 节点调用外部 `rsz` 并线性截断网权 `[1,5]`；`RouteBase` 依赖离散回退膨胀；`mpl` 在 `gpl` 前冻死 Macro | **引擎二连续求解器**：融合可微时序场（复用 LR/RS 弧权）、光滑拥塞/Pin 密度场与 Macro-Cell 混合尺寸联合布局 |
| **`src/dpl` + `cp_sat_placement`** | 并行 `DetailedMis`/`OptMirror`/棋盘格合法化；`python/openroad/cp_sat_placement.py` 有界精确局部布局（`openroad.local-placement.v1`） | 仍以阶段后全量合法化为主；未向 `rsz`/`drt` 提供亚毫秒级事务型局部行窗合法化与位移/Pin 密度即时代价 | **即时局部合法化服务**：通过 `dpl::Journal` 接入 `FusionTx`，并作为热点窗口精确微调求解器 |
| **`src/rsz` + `src/rmp`** | 已重构出 `Optimizer` + `MoveCommitter`（封装嵌套 ECO journal）+ `MoveCandidate/Generator` + `LRSubproblem`（并行 Jacobi 拉格朗日尺寸）+ `ResourceSharingSizingPolicy`（TCAD'18）+ `SkewLPSolver`（保 Hold 有用偏斜 LP）+ `SetupReroutePolicy` | `RepairDesign/Setup/Hold/RecoverPower` 与 `cts` 仍分阶段调用；Move 评估缺少实时合法化位移、拥塞/Pin-Access 代价；`rmp`/`acd_resynth` 未作为一等 `MoveGenerator` 纳入 | **引擎二并发事务优化器**：统一多目标代价 $\Delta J$，闭环整合逻辑重写、缓冲、尺寸、换层、合法化与有用偏斜 |
| **`src/cts`** | 并行 `SinkClustering`、`TechChar` 缓存、H-Tree 与多级时钟 NDR（`ClockTreeLevels`） | 以零偏斜构建为主，未直接消费 `rsz::SkewLPSolver` 输出的每 sink 目标延迟调度 $t_i$ | **引擎二 CCD 执行器**：接收目标偏斜调度，实现时钟树构建与数据路径联合收敛及 ICG 物理聚类 |
| **`src/grt` + `src/drt`** | BonnRoute GR（最小最大资源共享、持久对偶价 `incremental_bonnroute`、Sec.2.5 单瓦片容量、`extra_space` 耦合/功耗/良率、时序电容资源）+ CUGR + HeLEM-GR + BonnRouteDR（`BrIncrementalCore` Menger 保留件、`BrPinAccess`、`BrSameNetLabels`、`BrPartialRipup`、`BrSpeculativeRipup`） | Pin-Access 冲突图未前移至 `gpl`/`dpl`；Track Assignment 未升格为时序/SI 优化器；DR 顽固冲突无法回调 `MoveCommitter` 做 Patch 级单元微调 | **引擎三统一布线内核**：Pin-Access 冲突图前移 + 多资源时序/SI 协同布线 + Patch 级 DR/ECO 联合求解 |
| **`src/est` + `src/rcx` + `src/psm` + `src/ant`** | `est` 已支持 `estimateDetailedRouteRC()` 内存直传 ODB→STA（零 SPEF 磁盘 IO）与脏网增量更新；`rcx` 并行提取；`psm` SPD 求解器；`ant` 无锁检查 | `est::NetHash` 仍用非确定性指针哈希；Tier 0–3 寄生精度缺少统一校准模型；`psm` IR Drop 仍为事后签核；`sta` 缺少向量化 MCMM 与环内 SI Delta-Delay | **引擎四单一真相核心**：四级标定寄生阶梯 + 确定性增量 STA/SI 适配层 + 环内热启动 IR/Antenna 约束 |

---

## 2. 总体架构蓝图：从瀑布工具链到融合闭环内核

### 2.1 四层融合架构总览

```mermaid
flowchart TB
    subgraph CP["控制面与探索层 (Control Plane & Exploration Harness)"]
        direction LR
        FLOW["声明式收敛控制器 (Convergence Orchestrator)"]
        SNAP["零拷贝 CoW 内存快照/回滚 (Snapshot & Branching)"]
        SURR["内环物理代理模型 (Fast DRC/PA/SI/IR Surrogate)"]
        HARM["外环探索与 Agentic API (Python/C++ Metrics + Pareto)"]
    end

    subgraph SOLVERS["四大融合求解引擎 (Coupled Multi-Scale Solvers)"]
        direction LR
        E1["引擎一: 物理感知联合综合<br/>src/syn + Proto-Place/GR<br/>Word-IR / TechMap / Retiming / MBFF"]
        E2["引擎二: 可微布局与并发优化<br/>src/gpl + dpl + rsz + cts + rmp<br/>Multi-Field Place + Concurrent Opt + CCD"]
        E3["引擎三: Pin-Access 协同统一布线<br/>src/grt + drt (BonnRoute/CUGR)<br/>PA-Aware GR + SI Track + Patch Co-ECO"]
        E4["引擎四: 环内 Signoff 级分析核心<br/>src/est + rcx + dbSta + psm + ant<br/>Tier 0-3 RC + MCMM/SI + IR/EM/Ant"]
        E1 <-->|"物理时序/拥塞注解"| E2
        E2 <-->|"Pin-Access/对偶拥塞/增量GR"| E3
        E3 <-->|"Patch Co-ECO 回调"| E2
        E1 <-->|"统一增量查询"| E4
        E2 <-->|"统一增量查询"| E4
        E3 <-->|"统一增量查询"| E4
    end

    subgraph SPINE["统一增量数据与事务脊柱 (Unified Data & Transaction Spine)"]
        direction LR
        ODB["权威持久化底座<br/>odb::dbBlock (LEF/DEF/GDS/ODB)"]
        SOA["常驻代际 SoA 视图<br/>ord::FusionStore (CSR + SIMD Columns)"]
        BUS["确定性原子变更总线<br/>odb::DeltaBus (Epoch + ChangeSet)"]
        TX["跨引擎嵌套事务<br/>ord::FusionTx (Commit / Rollback)"]
        ODB <-->|"单一写入口同步"| SOA
        ODB -->|"原子事件发射"| BUS
        TX -->|"原子回放/撤销"| ODB
        TX -->|"跨引擎增量同步"| BUS
    end

    subgraph EXEC["异构确定性执行底座 (Deterministic Compute Substrate)"]
        direction LR
        CPU["多核 CPU 确定性调度<br/>utl::ThreadPool (Chunked / LPT / 1T==NT)"]
        VEC["向量化/可选 GPU 卸载<br/>AVX-512 / CUDA (FFT / IR-SPD / Batch STA)"]
    end

    CP <--> SOLVERS
    SOLVERS <--> SPINE
    SPINE <--> EXEC
```

### 2.2 架构红线与仓库工程约束

1. **上游边界纪律（`src/sta/` 保护）**：严格遵循 `AGENTS.md`，不在融合架构前两阶段侵入式改造上游 `src/sta/` 核心文件；所有增量脏前沿调度、确定性 ID 映射、SI 耦合延迟注入与多场景并行评估优先构建在 `src/dbSta/`、`src/est/` 与 `src/rsz/`；涉及 OpenSTA 内核 SoA/SIMD 向量化改造的部分以独立上游 RFC 推进。
2. **渐进式 Opt-In 演进**：所有新融合通道默认通过显式 Tcl/Python/配置开关启用（延续 PR #33/#34/#39/#55 的 opt-in 实践），仅在多设计基准上通过正确性、确定性与 PPA/Runtime 门禁后，再晋升为默认路径。
3. **单权威写入口（Single Source of Truth）**：严禁引擎私下缓存未受 `DeltaBus` 管理的派生状态（参考 [optimization-handoff.md](optimization-handoff.md) 第 5.2.3 节关于 `gpl` `kernel_rows_dirty_` 漏同步的教训）。

---

## 3. 统一增量数据底座与事务脊柱（Unified Data & Transaction Spine）

传统 OpenROAD 的性能与一致性瓶颈源于**多份“影子图”**：`odb`、`OpenSTA`、`gpl`、`dpl`、`grt`、`drt`、`rcx` 各自维护一套对象图、空间索引与局部缓存，跨阶段切换时反复重建、翻译、清空。

### 3.1 代际句柄与常驻 SoA 视图（`ord::FusionStore`）

将 FlashEDA 在 `src/gpl/src/soaStorage.h` 与 `src/gpl/src/placementColumns.h` 中验证成功的常驻列存（Resident SoA）范式推广为全流程共享内核视图 `ord::FusionStore`，与 `odb::dbBlock` 构成**“持久化规范层（ODB）+ 高性能计算列层（SoA）”**双层一致模型：

```cpp
namespace ord {

// 64-bit 代际安全句柄：防止跨事务/删除复用时的悬垂索引
template <typename Tag>
struct Handle {
  uint32_t index = 0;       // 连续列数组行号（0 为无效哨兵）
  uint32_t generation = 0;  // 槽位复用的单调代际号
  explicit operator bool() const { return index != 0; }
};

using InstId = Handle<struct InstTag>;
using PinId  = Handle<struct PinTag>;
using NetId  = Handle<struct NetTag>;

// 64B Cacheline 对齐的列缓冲区，天然支持 AVX-512 与可选 GPU 映射
template <typename T>
struct AlignedColumn {
  T* data = nullptr;
  uint32_t size = 0;
  uint32_t capacity = 0;
  uint64_t version_epoch = 0;  // 细粒度列版本号，支撑按需增量同步
};

// 全流程共享核心列视图（按访存热度拆分为 Cold/Warm/Hot 列簇）
struct FusionStore {
  // --- 逻辑拓扑（CSR 扁平邻接，稳定行号，按 canonical dbId 排序）---
  struct TopologyCSR {
    AlignedColumn<uint32_t> net_pin_offsets;   // size = num_nets + 1
    AlignedColumn<uint32_t> net_pins;          // PinId.index
    AlignedColumn<uint32_t> inst_pin_offsets;  // size = num_insts + 1
    AlignedColumn<uint32_t> inst_pins;         // PinId.index
    AlignedColumn<uint32_t> pin_to_net;        // Pin -> Net
    AlignedColumn<uint32_t> pin_to_inst;       // Pin -> Inst
    uint64_t topo_epoch = 0;
  } topo;

  // --- 几何列（gpl / dpl / est / grt / drt 共用坐标真相）---
  struct GeometryCols {
    AlignedColumn<int32_t> inst_lx, inst_ly;   // 整数 DBU，杜绝浮点边界误差
    AlignedColumn<int32_t> inst_w,  inst_h;
    AlignedColumn<uint8_t> inst_orient;        // odb::dbOrientType
    AlignedColumn<uint8_t> inst_flags;         // fixed / macro / clock / dont_touch / sequential
    AlignedColumn<int32_t> pin_x,   pin_y;     // 实时物理引脚中心或首选 AP 坐标
    AlignedColumn<uint32_t> inst_db_id;        // O(1) 双向映射 odb::dbInst::getId()
    AlignedColumn<uint32_t> net_db_id;         // O(1) 双向映射 odb::dbNet::getId()
    uint64_t geom_epoch = 0;
  } geom;

  // --- 物理场与时序/寄生摘要列（各求解器只读订阅，分析核独占写入）---
  struct AnalysisCols {
    AlignedColumn<float> net_worst_slack;      // 最差 setup slack（秒）
    AlignedColumn<float> net_hold_slack;       // 最差 hold slack（秒）
    AlignedColumn<float> net_rs_weight;        // Resource-Sharing / Lagrangian 临界权重
    AlignedColumn<float> net_total_cap;        // 当前保真级总电容（F）
    AlignedColumn<float> net_coupling_cap;     // 估算/提取耦合电容（F）
    AlignedColumn<uint8_t> net_rc_tier;        // ParasiticTier (0=Steiner,1=GR,2=Track,3=DR)
    AlignedColumn<float> inst_ir_drop;         // 静态/动态 IR Drop（V）
    AlignedColumn<float> inst_pin_access_cost; // Pin-Access 阻塞风险代价
    uint64_t timing_epoch = 0;
  } analysis;
};

}  // namespace ord
```

**核心工程收益**：
- **消除重复翻译**：`gpl`、`dpl`、`est`、`grt`、`rsz` 不再各自遍历 `dbBlock` 重构网表和坐标数组，直接共享 `GeometryCols` 与 `TopologyCSR`。
- **修复非确定性隐患**：所有脏集合与归约顺序严格使用 `net_db_id` / `inst_db_id`（对应 `sta::Network::id`），彻底消灭 `src/est/include/est/EstimateParasitics.h` 中 `NetHash` 使用裸指针哈希带来的跨运行非确定性。
- **保留 ODB 权威性**：外部 I/O（LEF/DEF/GDS/ODB 读写、GUI/Web 渲染）仍直接操作 `odb::dbBlock`；`FusionStore` 通过唯一同步桥监听 `DeltaBus` 增量刷新。

### 3.2 结构化原子变更总线（`odb::DeltaBus` & `ChangeSet`）

目前 `odb::dbBlockCallBackObj` 以逐条虚函数回调驱动各模块（`est::OdbCallBack`、`rsz::OdbCallBack`、`psm::PDNSim`），缺乏**批量聚合、空间包围盒合并、版本代际号与确定性去重**。

在 `odb::dbBlockCallBackObj` 之上建立单一权威的 `odb::DeltaBus`：

```cpp
namespace odb {

enum class DeltaMask : uint32_t {
  kNone         = 0,
  kPlacement    = 1u << 0,  // 实例坐标 / 朝向 / 锁状态变更
  kMasterSwap   = 1u << 1,  // Resize / VtSwap / 镜像（影响电容/尺寸/PA）
  kConnectivity = 1u << 2,  // 连线、增删缓冲器/单元、Pin Swap
  kPinAccess    = 1u << 3,  // 首选 Access Point 集合变更
  kGlobalRoute  = 1u << 4,  // 3D GR 拓扑/层分配/NDR 变更
  kDetailRoute  = 1u << 5,  // 金属图形/通孔变更（含净线指纹变更）
  kParasitics   = 1u << 6,  // ODB dbCapNode/dbRSeg/dbCCSeg 变更
  kClockSpec    = 1u << 7,  // Useful Skew 延迟约束或时钟树结构变更
};

struct ChangeSet {
  uint64_t from_epoch = 0;
  uint64_t to_epoch   = 0;
  uint32_t mask       = 0;

  // 严格按 canonical dbId 升序去重，保证所有下游消费顺序 100% 确定
  std::vector<uint32_t> dirty_inst_ids;
  std::vector<uint32_t> dirty_net_ids;
  std::vector<odb::Rect> dirty_bboxes;  // 空间脏区，供 dpl/grt/drt/rcx/ant 做局部裁剪
};

class IDeltaSubscriber {
 public:
  virtual ~IDeltaSubscriber() = default;
  virtual uint32_t interestMask() const = 0;
  virtual void onDeltaFlush(const ChangeSet& delta) = 0;
};

}  // namespace odb
```

**各子系统订阅契约**：

| 订阅引擎 | 关注 `DeltaMask` | 精确增量响应动作（替代全量重算） |
| :--- | :--- | :--- |
| **`ord::FusionStore`** | 全部 | 更新对应行 `GeometryCols`；仅当 `kConnectivity` 置位时按脏区间局部重建 CSR |
| **`est::EstimateParasitics`** | `kPlacement \| kMasterSwap \| kConnectivity \| kGlobalRoute \| kDetailRoute` | 仅将 `dirty_net_ids` 标入确定性有序脏队列；按当前保真层级增量刷新 RC 并通知 `dbSta` |
| **`dbSta` 增量桥** | `kMasterSwap \| kConnectivity \| kParasitics \| kClockSpec` | 精确标记受影响 Driver/Load 顶点前沿，避免全局重算 Arrival/Required |
| **`dpl::Opendp`** | `kPlacement \| kMasterSwap \| kConnectivity` | 仅更新 `dirty_bboxes` 覆盖的行位图（Pixel Grid）与受影响邻居合法性 |
| **`grt`（BonnRoute/CUGR）** | `kPlacement \| kConnectivity \| kPinAccess` | 仅重算 `dirty_net_ids` 并在持久对偶价格下执行增量资源共享（`incremental_bonnroute`） |
| **`drt`（BonnRouteDR/FlexDR）** | `kPlacement \| kMasterSwap \| kGlobalRoute \| kPinAccess` | 复用现有 `BrIncrementalCore`（Menger 保留件/预留件）与增量 Pin-Access，只重布 `dirty_bboxes` 与脏网 |
| **`rcx` / `ant` / `psm`** | `kDetailRoute \| kMasterSwap \| kPlacement` | `rcx` 仅重提 `dirty_bboxes` 窗口内 2.5D 耦合；`ant` 仅重算脏网比率；`psm` 热启动局部电流 RHS |

### 3.3 跨引擎嵌套事务（`ord::FusionTx`）与 CoW 内存快照

当前 `src/rsz/src/MoveCommitter.hh` 已通过 `odb::dbJournal` 实现了嵌套 `beginJournal() / commitJournal() / restoreJournal()`，且 `dbJournal` 已能保存/恢复 `InstAccessPoints`。但在真实融合优化中，一次尝试性 Move 不仅修改 `odb`，还会触发 `dpl` 局部合法化位移、`est` 增量寄生、`grt` 对偶需求变动与 `drt` 局部线网修改。

设计统一的跨引擎嵌套事务管理器 `ord::FusionTx`：

```cpp
namespace ord {

enum class TxScope : uint32_t {
  kNetlistOnly  = 1u << 0,  // odb::dbJournal
  kLegalization = 1u << 1,  // dpl::Journal（局部行位移回滚）
  kParasitics   = 1u << 2,  // est 脏集与受影响 net 的 RC 快照
  kGlobalRoute  = 1u << 3,  // grt 树与边需求增量撤销栈
  kDetailRoute  = 1u << 4,  // drt 局部 patch 图形与 pin access 撤销栈
};

class FusionTx {
 public:
  explicit FusionTx(FusionContext& ctx, uint32_t scope_mask);
  ~FusionTx();  // RAII：若未显式 commit()，自动执行严格逆序 rollback()

  void commit();    // 嵌套时将增量日志合并至父事务；顶层时 flush DeltaBus
  void rollback();  // 按栈逆序撤销 DR -> GR -> Est -> DPL -> ODB，并校验 epoch 还原

 private:
  FusionContext& ctx_;
  uint32_t scope_mask_;
  uint64_t saved_epoch_;
  bool committed_ = false;
};

}  // namespace ord
```

**零拷贝内存快照（In-Memory CoW Checkpoint）**：
面向 Phase 4 的多保真探索与外环 Agentic 调优，传统 `write_db` / `read_db` 序列化到磁盘耗时数秒至数十秒。在 `FusionStore` 的页对齐 SoA 列基础上，支持两级内存快照：
1. **逻辑/布局轻量快照（< 5 ms）**：记录当前 `epoch` 并对热列（坐标、朝向、Master ID、网权）执行页级 Copy-on-Write 引用计数分叉；只读列共享物理页，写入页按 4 KiB/64 KiB 块写时复制。
2. **全状态只读分支（Forkless Slab Checkpoint）**：通过 `odb::dbJournal` 反向 Delta 栈 + `FusionStore` 列版本表，在同一进程内支持多候选配方试探并零磁盘 IO 回退到任意历史里程碑（如 `post-proto`、`post-place`、`post-cts`、`post-gr`）。

### 3.4 确定性并发原语契约（`1T == NT` Bit-Exactness）

将 FlashEDA 在 `gpl-soa` 与 `BonnRoute` 中沉淀的确定性规则上升为全内核强制原语：
1. **静态确定性顺序**：所有并行循环输出归约必须按 canonical `dbId` / CSR 槽位顺序合并，严禁遍历 `std::unordered_set<ptr*>` 产生副作用顺序。
2. **冻结快照并行计算 + 串行确定性提交（Frozen-Snapshot Jacobi Pattern）**：全面推广 `LRSubproblem::snapshot()/evaluateSnapshot()`、`ResourceSharingSizingPolicy` 与 `BonnRouteParams::batch_size` 冻结批模式——工作线程仅在只读冻结快照上并发打分/搜索，主线程按确定性顺序冲突消解与提交。
3. **浮点契约**：涉及跨线程坐标/力/延迟累加的关键核编译时强制 `-ffp-contract=off`，并行密度散射采用整数定点数或确定性私有网格归约（延续 `gpl-soa.md` 方案）。
4. **CI 门禁**：任何并发算法合入必须通过 `1T` 与 `8T` 坐标/网表/时序逐比特对拍（或显式标注为受控非确定性探索模式，默认关闭）。

---

## 4. 引擎一：物理感知联合综合与原型规划（Physical-Aware Synthesis）

### 4.1 痛点定位：为什么必须改造 `src/syn`

当前 `src/syn` 已经具备极佳的现代化起点：
- 直接集成 `slang` SystemVerilog 前端；
- 拥有基于 `prjunnamed` 的原生字级 IR（`syn::Graph`、`Bundle`、`ControlNet`、`Adc`、`Mul`、`Mux`、`Dff`、`Target`）；
- 已实现位并行真值表 NPN 工艺映射（`combinational_mapper_npn`）、OpenMP 并行映射、ACD 布尔重综合（`acd_resynth`）与直接 ODB 导出（`flow/export.cc`）。

但它当前存在四项关键缺口，使其无法承担融合前端职责：
1. **物理盲区**：`combinational_mapper_npn` 与 `acd_resynth` 仅优化单位门数或无负载逻辑级数，完全不知道 Macro 位置、芯片纵横比、高扇出线长延迟与拥塞热点。
2. **过早破坏高层结构**：强制全打平，丢失实例化 Macro 名称与算术数据通路（加法器树、乘法器、Mux 链）的位切片（Bit-slice）拓扑信息。
3. **不支持锁存器与 ICG 保留**：现代低功耗数字设计大量依赖集成时钟门控（ICG），需在 `syn::Graph` 中作为一等黑盒/专用 `Target` 保留而非误判组合环。
4. **单向一次性导出**：`export` 写完 ODB 即丢弃 `syn::Graph`，后端布局优化无法回查布尔等价关系与字级结构。

### 4.2 五步闭环物理综合架构（Proto-Physical Synthesis Loop）

```mermaid
flowchart LR
    RTL["SystemVerilog RTL<br/>+ SDC + Liberty + Floorplan/Macro"]
    ELAB["1. 字级展开与结构标注<br/>slang → syn::Graph<br/>保留 Macro/ICG/Datapath Tags"]
    COARSE["2. 粗粒度快速映射 + 原型布局<br/>Fast Area Map → Mixed-Size Proto-Place<br/>(gpl SoA 粗解 + RUDY 拥塞场)"]
    RC["3. 原型寄生与物理时序反标<br/>est Proto-Steiner / 粗 GR<br/>→ PhysicalTimingAnnotation"]
    PHYOPT["4. 物理感知重构与映射<br/>• Physical TechMap (NPN + Elmore + Cong)<br/>• Physical ACD Resynth<br/>• Datapath Bit-Slicing Hints<br/>• Physical Retiming & MBFF Banking"]
    EXPORT["5. 同步至 FusionStore + LEC 边界<br/>保留 Provenance Tag 供后期局部重写"]

    RTL --> ELAB --> COARSE --> RC --> PHYOPT
    PHYOPT -->|"残余违例 > 阈值 (最多 2 轮增量)"| COARSE
    PHYOPT --> EXPORT
```

### 4.3 关键数据结构与算法细化

#### 1. 物理注解反标结构（`syn::PhysicalContext`）

在 `syn::Graph` 侧引入轻量级非侵入式物理反标表，按 `syn::Net`（`uint32_t`）连续数组索引：

```cpp
namespace syn {

struct PhysicalNetAnnotation {
  int32_t drv_x = 0, drv_y = 0;       // 驱动端原型坐标 (DBU)
  int32_t bbox_hpwl = 0;              // 扇出包围盒半周长 (DBU)
  float   est_wire_cap = 0.0f;        // 原型 Steiner/GR 互连电容 (F)
  float   est_wire_delay = 0.0f;      // 互连 Elmore 延迟 (s)
  float   arrival_time = 0.0f;        // 物理反标 Arrival (s)
  float   required_time = 0.0f;       // 物理反标 Required (s)
  float   local_congestion = 0.0f;    // 驱动端所在 GCell RUDY/GR 拥塞度 [0, ∞)
  uint32_t datapath_group_id = 0;     // 所属算术/Mux 数据通路组 ID（0 表示随机逻辑）
  uint16_t bit_slice_index = 0;       // 位切片行号，引导后续位对齐布局
};

}  // namespace syn
```

#### 2. 物理感知 NPN 工艺映射代价函数（升级 `combinational_mapper_npn`）

传统 `combinational_mapper_npn` 在枚举 $K$-feasible cut（$K \le 6$）时，选择单元 $c$ 的代价仅依赖局部面积与名义延迟。物理感知映射将每个 cut 的到达时间与代价修改为：

$$
\text{AT}_{\text{phys}}(v, c) = \max_{u \in \text{leaves}(c)} \Big(\text{AT}_{\text{phys}}(u) + d_{\text{gate}}\big(c, u,\; C_{\text{load}}^{\text{phys}}(v)\big)\Big) + d_{\text{wire}}^{\text{proto}}(v)
$$

$$
\text{Cost}_{\text{map}}(v, c) = w_A \cdot \text{Area}(c) \cdot \big(1 + \kappa_{\text{cong}} \cdot \max(0, \rho_{\text{cong}}(v) - \rho_0)\big) + w_P \cdot P_{\text{leak}}(c) + w_T \cdot \max\big(0,\; \text{AT}_{\text{phys}}(v,c) - \text{RT}(v)\big)
$$

- **拥塞感知面积惩罚**：当原型位置处于高拥塞区（$\rho_{\text{cong}}(v) > \rho_0$）时，映射器自动偏好高聚合度复杂门（如 AOI22/OAI21）以减少内部互连引脚数和局部 Pin Density，而不是盲目铺开大量 2 输入门。
- **物理负载驱动选型**：直接使用 `est_wire_cap` 与原型扇出输入电容查 Liberty 表，避免先映射最小驱动单元再由后端 `rsz` 大规模推倒重来。
- **高扇出边界前移**：原型映射阶段即识别长距/高扇出控制网，在拓扑层面拆分复制（Logic Duplication across Macro Channels），避免绕过 Macro 产生不可修复的长线违例。

#### 3. 字级数据通路位切片（Datapath Bit-Slicing）与物理重定时（Physical Retiming）

- **位切片引导**：在 `syn::Graph` 的 `bitblast` 之前，识别连续位宽的 `Adc`、`Mul`、`Shl`、`Mux` 链，为每个位 $b \in [0, W-1]$ 写入 `(datapath_group_id, bit_slice_index = b)` 元数据；导出到 ODB/FusionStore 时，转化为软性相对坐标/行对齐引导约束供 `gpl` 使用，显著降低总线交叉拥塞。
- **物理感知 MBFF 与 Retiming**：结合原型坐标执行寄存器聚合（仅聚合空间半径 $r_{\max}$ 内、共享时钟与使能、且不恶化时序裕量的寄存器为 2/4/8-bit MBFF，直接衔接 `src/gpl/src/mbff.h`），并在关键跨 Macro 长组合路径上评估受控前向/后向 Retiming，同时输出等价性检查映射点（LEC Cutpoints）供形式验证工具（如 ABC CEC/SEC 或商用 LEC）验证。

---

## 5. 引擎二：可微混合尺寸全局布局与并发优化（Place-Opt & CCD）

传统 OpenROAD 将 `mpl → pdn → gpl → dpl → rsz → cts` 拆成六个独立批处理命令，导致严重的**布局-优化-时钟震荡**。引擎二将其整合为一个连续-离散耦合求解系统。

### 5.1 多物理场可微全局布局（升级 `src/gpl`）

在现有 Resident SoA（`NesterovBaseCommon` + 融合多场 FFT）基础上，将全局布局升级为统一可微多物理场优化问题：

$$
\min_{\mathbf{x}, \mathbf{y}} \; \underbrace{\sum_{e \in E} w_e^{\text{RS}} \cdot \text{WA}_e(\mathbf{x},\mathbf{y}; \gamma)}_{\text{时序加权光滑线长}}
+ \lambda_D \underbrace{\Phi_{\text{elec}}(\mathbf{x},\mathbf{y})}_{\text{静电密度势}}
+ \lambda_C \underbrace{\Phi_{\text{cong}}(\mathbf{x},\mathbf{y})}_{\text{光滑拥塞/Pin密度势}}
+ \lambda_T \underbrace{\Phi_{\text{elmore}}(\mathbf{x},\mathbf{y})}_{\text{关键路径平滑延迟势}}
+ \lambda_{\text{DP}} \underbrace{\Phi_{\text{slice}}(\mathbf{x},\mathbf{y})}_{\text{数据通路对齐项}}
$$

四项关键升级：

1. **用连续拥塞势替代离散回退膨胀（根治 `RouteBase` 2.7× 迭代退化）**：
   - 现状诊断（[optimization-handoff.md](optimization-handoff.md) 第 4 节 P4）：`RouteBase` 依赖多次回退重跑与单元膨胀，在 AES 上占 55% 迭代，在 `macro03`/`large01` 上使末轮迭代号飙升至 2.2–2.7×。
   - 重构设计：在密度网格上直接计算连续可微的 **RUDY 拥塞场 + 局部 Pin 密度场**（以及来自 PDN/Macro 的静态布线阻塞扣减），将其作为附加电荷项 $\rho_{\text{eff}}(i,j) = \rho_{\text{cell}}(i,j) + \alpha_c \cdot \max(0, U_{\text{rudy}}(i,j) - C_{\text{avail}}(i,j)) + \alpha_p \cdot \rho_{\text{pin}}(i,j)$ 注入**已有的融合多场 FFT 泊松求解器**，直接生成光滑排斥梯度 $\nabla \Phi_{\text{cong}}$，无需回退重启 Nesterov 动量。
2. **用拉格朗日/资源共享弧权替代截断网权（升级 `TimingBase`）**：
   - 现状：`TimingBase::computeTimingNetWeight` 仅取最差 10% 网做线性截断 `[1, 5]`，容易引发次关键路径反超震荡。
   - 重构设计：复用 `rsz::ResourceSharingSizingPolicy` 的前向/后向 log-sum-exp 路径权重（满足流量守恒），直接生成连续光滑的网权重 $w_e^{\text{RS}}$ 与一阶 Elmore RC 延迟梯度 $\partial d_e / \partial \mathbf{x}$，且仅在溢流阈值平滑过渡点执行增量 `est` + `dbSta` 刷新，不破坏 Nesterov 步长连续性。
3. **混合尺寸 Macro-Cell 联合求解（桥接 `mpl` 与 `gpl`）**：
   - 将软/硬 Macro 纳入同一 Nesterov 求解循环（带 Macro 专属更大预条件子与 Halo 保护区），在早期低溢流阶段（overflow > 0.35）允许 Macro 与标准单元共同演化，随后对 Macro 执行整数合法化与方向固定（可调用 `mpl` 边界约束），彻底消除“先盲目冻死 Macro，再硬塞标准单元”造成的通道拥塞与绕线死锁。
4. **融合多物理约束场**：统一整合现有的 `ioPinBase`、`clockBase`、`powerBase` 与新增的 `psm` 早期 IR 热点势，高翻转率单元（时钟缓冲器、高活跃度寄存器）在布局期自动远离电源网格薄弱点。

### 5.2 事务型并发统一优化器（升级 `src/rsz`）

基线代码中 `src/rsz` 已具备极佳骨架：`Optimizer`、`MoveCommitter`、`LRSubproblem`、`ResourceSharingSizingPolicy`、`SetupReroutePolicy` 与 `move/` 目录下的 `MoveCandidate`/`MoveGenerator`。

下一代重构将其升级为**多目标、物理闭环、事务型并发优化内核**：

#### 1. 统一增量代价函数 $\Delta J$

所有原子变换统一接受同一标量拉格朗日代价评估（不再割裂 `repair_design`、`repair_setup`、`repair_hold`、`recover_power`）：

$$
\Delta J(m) = \alpha_{\text{tns}} \Delta \text{TNS} + \beta_{\text{wns}} \Delta \text{WNS} + \gamma_{\text{hold}} \Delta \text{HoldViol} + \eta_{\text{pwr}} \Delta P_{\text{tot}} + \delta_{\text{area}} \Delta A + \lambda_c \Delta \Phi_{\text{cong}} + \lambda_p \Delta \Phi_{\text{PA}} + \lambda_{\text{disp}} \Delta D_{\text{legal}}
$$

其中权重系数 $(\alpha, \beta, \gamma, \eta, \delta, \lambda_c, \lambda_p, \lambda_{\text{disp}})$ 由外层收敛控制器按当前物理阶段动态退火（例如：Pre-CTS 侧重 TNS/Area/Congestion；Post-CTS 激活 Hold 与 Pin-Access 权重；Post-Route 严控 Displacement 与 DRC 风险）。

#### 2. 统一原子变换目录（Unified Move Catalog）

| Move 类别 | 现有代码基础 | 融合架构增强 |
| :--- | :--- | :--- |
| **Sizing & $V_t$ Swap** | `SizeUp*` / `SizeDownFanout*` / `VtSwap*` / `LRSubproblem` / `ResourceSharingSizingPolicy` | 结合 `FusionTx` 校验局部行空闲与 Pin-Access 变化；Jacobi 并行批评估支持多 Corner |
| **Pin Swap & Mirror** | `SwapPins*` / `dpl::OptMirror` | 联合评估引脚电容差异、本地线长缩短与 Pin-Access 轨道冲突消解 |
| **Buffering & Rebuffering** | `Buffer*` / `Unbuffer*` / `RebufferPlannerPool` | Van Ginneken 缓冲树直接查询 3D-GR 拥塞/层 RC 表，自动避开拥塞 GCell 与 Macro 阻塞 |
| **Cloning & SplitLoad** | `Clone*` / `SplitLoad*` | 按空间聚类拆分扇出，复制单元直接落位于目标扇出群重心并即时合法化 |
| **Layer Promotion & NDR** | `SetupReroutePolicy` / `RerouteCandidate` | 直接向 `BonnRoute` GR 申请高层低阻金属层范围或加宽间距 NDR，并实时扣减高层容量预算 |
| **Local Boolean Resynthesis** | `src/syn/src/flow/acd_resynth.cc` / `src/rmp` | 封装为 `LocalResynthGenerator`：提取关键路径 4–6 输入窗口，基于真实物理引脚坐标与到达时间做局部布尔重构 |
| **Exact Micro-Window Placement** | `python/openroad/cp_sat_placement.py` | 针对 WNS Top-$K$ 顽固关键路径窗口（10–30 单元），触发有界 CP-SAT/SAT 联合微调位移与镜像 |

#### 3. 亚毫秒级即时局部合法化（On-the-Fly Legalization inside `FusionTx`）

为彻底消除“优化器把 50 个 Buffer 堆在同一个坐标，事后 DPL 推走 50 µm 导致时序崩盘”的问题：
- `dpl::Opendp` 暴露轻量级事务接口 `LegalizeLocalWindow(FusionTx&, const std::vector<dbInst*>&, int max_disp_sites)`，基于 `dpl::Journal` 仅在受影响局部行窗内执行最小位移合法化并返回 `disp_delta` 与局部行密度增量。
- 在 `MoveCommitter::commit(candidate)` 内部：`candidate.apply()` → `dpl::LegalizeLocalWindow()` → `est` 局部增量更新受影响 Net（含因推挤被动移动的邻居单元扇出网！）→ `dbSta` 增量更新前沿 → 计算完整 $\Delta J$；若 $\Delta J < 0$ 则 `tx.commit()`，否则 `tx.rollback()` 零残留回退。

### 5.3 并发时钟与数据优化（Concurrent Clock & Data, CCD / Useful Skew）

基线代码中 `src/rsz/src/SkewBudget.hh` 已经实现了极其扎实的 `SkewLPSolver`（两阶段最小扰动 LP：Phase 1 最大化最差 Setup Slack $\varepsilon$ 且带 `preserve-hold` 下界保证恒有解；Phase 2 最小化 TNS 与总扰动 $\sum |t_i|$，且支持 `one_sided` 纯加延迟物理可实现调度！）。

将其打通为全流程 **三阶段 CCD 闭环**：

1. **Pre-CTS（虚拟有用偏斜预算）**：
   - 在 Place-Opt 后期调用 `SkewLPSolver`（允许双向小幅预借 $|t_i| \le \text{max\_skew}_{\text{pre}}$），识别“可通过时钟偏斜轻松解决的假瓶颈”，避免 `rsz` 在这些路径上浪费大量面积/功耗去过度 Upsize 或插 Buffer；只集中资源优化真正的全局关键环路（Critical Cycle / Negative-Slack Loop）。
2. **CTS 构建（偏斜感知时钟树综合，升级 `cts::TritonCTS`）**：
   - 将 `SkewLPSolver`（`one_sided = true`）生成的每寄存器目标延迟向量 $\mathbf{t}^*$ 作为一等输入传入 `TritonCTS`：
     - `SinkClustering` 按**空间坐标 + 目标延迟 $t_i^*$**（即 3D 特征 $(x_i, y_i, \alpha t_i^*)$）联合聚类，避免把目标延迟相差 150ps 的寄存器聚在同一叶子缓冲器下。
     - `HTreeBuilder` 与叶子延迟匹配器直接按 $t_i^*$ 匹配各级缓冲与绕线长度，同时感知 `gpl` 拥塞热力图与 `psm` 局部 IR 压降，并将 ICG 门控单元物理聚类在受控寄存器群重心。
3. **Post-CTS / Post-Route（增量微调 CCD）**：
   - 真实时钟树落地后，依据实际传播时钟（Propagated Clocks）与真实寄生，在 `rsz::Optimizer` 中开放时钟树叶子缓冲器局部 Resize / 延迟微调 Move（严格受 Hold Guardband 与时钟最大转换时间约束），与数据路径同步联合收敛。

---

## 6. 引擎三：Pin-Access 协同统一布线与 Patch 级联合 ECO

FlashEDA 已在 `src/grt/src/cugr/src/BonnRoute*.cpp` 与 `src/drt/src/br/` 构建了具备国际先进数学基础的 BonnRoute GR/DR 架构（最小最大资源共享、持久对偶价格、Sec. 2.5 容量模型、Menger 增量保留件、多标签同网规则与动态 Pin-Access）。引擎三围绕“打破 PA / GR / TA / DR / ECO 五堵墙”完成最后两步架构升维。

### 6.1 Pin-Access 冲突图前移（PA-Aware Placement & GR）

传统流程在 DR 阶段才发现“GCell 总轨道够用，但局部密集标准单元的 M1/M2 引脚接入点互相封死导致不可解 DRC”。

- **提前提取紧凑 PA 摘要**：在 DPL 合法化后（乃至 `gpl` 末期的高密度区域），复用 `BrAccessFootprint` 与 `FlexPA` 的单单元/邻接对接入分析，为每个 GCell 统计：
  - **有效接入阻塞轨道数** $B_{\text{PA}}(g, l)$（含 EOL 间距、通孔压占、邻接标准单元冲突图中的不可同时满足边）；
  - **单单元接入风险分** `inst_pin_access_cost`（写回 `FusionStore::analysis`）。
- **双向消费**：
  1. 注入 `BonnRouteCapacity`（Sec. 2.5 单瓦片与瓦片内容量模型）的底层金属可用轨道扣减，使 GR 从一开始就绕开真实 PA 死区；
  2. 反向馈入 `dpl`（局部单元翻转/微平移消解 PA 冲突对）与 `rsz`（$\Delta \Phi_{\text{PA}}$ 代价项，防止 Resize 换入引脚极难接入的单元）。

### 6.2 多资源时序/SI/功耗协同全局布线（升级 `BonnRoute` GR）

在现有 `BonnRouteParams`（已支持 `extra_space`、`power_target`、`yield_target`、`BonnRouteTiming` 层范围与电容资源）基础上，实现统一拉格朗日资源共享：

- **多资源向量**：每个 GCell 边 $e$ 的拥塞资源、全局目标资源（线长+通孔）、每条关键网的**电容/延迟上限资源**（基于 `est` 校准层 RC 与 `rsz` 弧临界度）、以及高活跃度/关键网的**耦合串扰/功耗资源**（由 `extra_space` 间距 $s(n,e)$ 调节侧壁耦合电容）。
- **关键网高层提升与 NDR 协同**：在 GR 资源共享循环内直接联合决策拓扑与层分配——长距离负裕量网优先占用低阻高层金属并预留双倍间距/屏蔽轨（计入边需求），短网留在底层，消除“GR 乱分底层 → 事后 `SetupReroutePolicy` 强行提层引发二次拥塞”的震荡。
- **持久对偶价格增量复用**：在 Place-Opt / CTS / Post-Route ECO 每次调用 `global_route -incremental` 时，保持 `BonnRoute` 对偶价格热启动，仅重布 `DeltaBus` 报告的 `dirty_net_ids` 及其溢出邻域，实现秒级甚至百毫秒级增量 GR。

### 6.3 时序与串扰驱动的 Track / Layer Assignment（升格 TA 阶段）

将 GR 指南（Guides）到详细布线（DR）之间的 Track Assignment 从“可有可无的快速粗排线”升格为**一等 SI/Timing 优化器**：
- 在并行 Panel（行/列带）内对跨 GCell 长线段求解带权区间/轨道分配：
  - 最小化通孔折返与 Pin-Access 对齐偏置；
  - 对**时序窗口重叠（Timing Window Overlap）**的受害网与攻击网施加平行走线长度（Parallel Run Length, PRL）耦合惩罚；
  - 对 Top 关键时钟网与负裕量数据网优先分配带相邻空闲轨或电源屏蔽轨的槽位；
- 输出的轨道级 2.5D 线段直接输入 `est`（Tier 2 寄生），在进入耗时最高的 DR 之前提前暴露 90%+ 的真实 RC 与 SI 违例。

### 6.4 Patch 级联合 DR + Micro-ECO 闭环（`BonnRouteDR` + `FusionTx`）

传统详细路由器遇到局部顽固 DRC/Antenna/Timing 违例时，只能在冻死的单元布局上死磕纯几何绕线。

设计 **Patch-Level Co-ECO** 协同接口：

```cpp
namespace drt::br {

struct PatchEcoRequest {
  odb::Rect patch_bbox;                         // 顽固冲突局部包围盒（如 3×3 GCell）
  std::vector<uint32_t> failing_net_ids;        // 无法收敛 DRC/Timing/Antenna 的线网
  std::vector<uint32_t> candidate_inst_ids;     // 包围盒内可微调的非固定标准单元
  enum class Trigger : uint8_t { kStubbornDRC, kPinAccessDeadlock, kTimingSI, kAntenna } trigger;
};

}  // namespace drt::br
```

执行协议：
1. **锁定边界与保留件**：当 `BonnRouteDR` 在某局部 Patch 经 `BrPartialRipup` + `BrSpeculativeRipup` 仍残余顽固违例时，利用已实现的 `BrIncrementalCore::keptPieces()` 与 `reservedPieces()` 冻结 Patch 外部全部合法走线，仅拆开 `failing_net_ids` 位于 `patch_bbox` 内的片段。
2. **开启跨引擎 `FusionTx` 执行协同微调**：允许 `rsz::MoveCommitter` 与 `dpl`（或小窗 `cp_sat_placement`）对 `candidate_inst_ids` 尝试有限集合动作：**Pin Swap、Cell Mirror、±1~3 Site 微平移、同尺寸/缩尺寸等价单元替换或局部跳线/天线二极管插入**。
3. **局部重布与原子判优**：仅对受影响组件运行增量 `BrPinAccess` + `BonnRouteDR` 局部搜索 + 增量 `est`/`dbSta`/`FlexGC` 检查；若 DRC 降为 0 且 $\Delta J \le 0$，则 `tx.commit()`，否则毫秒级 `tx.rollback()`。

---

## 7. 引擎四：环内 Signoff 级统一分析核心（Single Golden Analysis Core）

消灭“布局时 +50ps、签核时 −300ps”鸿沟的唯一途径，是全流程共享**同一套增量分析引擎**与**标定一致的多保真物理模型**。

### 7.1 四级标定寄生参数阶梯（`src/est` + `src/rcx`）

基线代码中 `src/est/include/est/EstimateParasitics.h` 已定义 `ParasiticsSrc::{kNone, kPlacement, kGlobalRouting, kDetailedRouting}`，且 PR #63 已实现 `estimateDetailedRouteRC()` 直接从 ODB 内存对象（`dbCapNode`/`dbRSeg`/`dbCCSeg`）加载至 OpenSTA `ConcreteParasitics`（零 ASCII SPEF 磁盘 I/O）。

将其升级为**四级无缝衔接、参数同源标定的多保真寄生阶梯**：

| 阶梯 | 名称 | 几何输入源 | 适用阶段 | 寄生精度特征 | 单次增量延迟目标 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Tier 0** | Proto-Steiner | `stt`（Flute/PD）+ 原型/全局坐标 | `syn` 物理闭环、`gpl` | 2D Steiner 线长 + 标定均层 RC + 平均换层通孔电阻 | 微秒/网 |
| **Tier 1** | 3D-GR + Via Stack | `BonnRoute`/`CUGR` 3D 路由树 | `place-opt`、`cts`、`grt` | 按实际金属层查表 + 精确通孔堆叠 + 拥塞耦合系数 | 数十微秒/网 |
| **Tier 2** | Track-Level 2.5D | TA 轨道线段与相邻轨占用图 | `track-opt`、Pre-DR ECO | 含相邻平行走线（PRL）估算耦合电容 $C_c$ 与精确层宽/NDR | 亚毫秒/网 |
| **Tier 3** | Incremental 2.5D RCX | `drt` 真实详细几何图形 | `drt` Patch ECO、Signoff 闭合 | 并行 `rcx` 局部窗口提取，内存直传 `dbCapNode`/`dbCCSeg` → `ConcreteParasitics` | 毫秒/脏窗口 |

**自标定机制（Auto-Calibration）**：
- 在首次完成代表性子集（或早期试跑）的 Tier 3 提取后，按 `(layer, fanout_bucket, congestion_bucket)` 自动拟合 Tier 0/1/2 的电阻/电容/通孔校准因子（Layer RC Scaling & Coupling Multiplier），存入 `est::WireRC` 标定表，确保 Tier 1 → Tier 3 的 WNS/TNS 相关性漂移控制在 **< 5%** 以内。
- 彻底修复 `est::NetHash` 指针哈希问题，统一采用 `dbNet::getId()` / `sta::Network::id()` 作为有序哈希键，保证并行提取与增量更新逐比特确定。

### 7.2 增量 MCMM、SI Delta-Delay 与 POCV 演进策略（严守 `src/sta/` 边界）

兼顾工业级签核精度与 `AGENTS.md` 对上游 `src/sta/` 的保护原则，采取**双层解耦演进**：

1. **近期/中期（零侵入 `src/sta/`，在 `src/dbSta/` + `src/est/` + `src/rsz/` 落地）**：
   - **确定性增量前沿批调度**：通过 `DeltaBus` 聚合 `dirty_net_ids`，批量写入 `ConcreteParasitics` 后触发一次层次化多线程 BFS 更新（复用 PR #32 的 edge-id 感知与共享计数 chunk 拉取），消除逐 move 反复进出 STA 的启动开销。
   - **环内 SI 串扰估算**：在 Tier 2（Track）与 Tier 3（`rcx` `keep_coupling_caps=true`）模式下，在 `src/est`/`src/dbSta` 层基于攻击网/受害网时序窗口重叠与有效开关因子（Effective Switching Factor, $k \in [0, 2]$，替代死板的固定 Miller 因子 1.0）计算耦合电容折算或增量 Delta-Delay 注解，提前遏制盲目插大驱动缓冲器引发的串扰恶化。
   - **多场景（MCMM）并发约束评估**：扩展 `rsz/src/policy/ParallelEvalState` 与 `LRSubproblem::GateSnapshot`，在工作线程上对多个活跃 `sta::Scene`（如 SS-Setup + FF-Hold + Typ-Power）同步打分，根治“修好 Setup 崩掉 Hold、修好 SS 崩掉 FF”。
2. **长期上游协同 RFC（面向 `The-OpenROAD-Project/OpenSTA` 提交上游提案）**：
   - 推动 OpenSTA 核心时序图向 **SoA 顶点/边延迟列存**演进，支持单指令多场景（SIMD 4–8 Corner 向量化传播）、原生 CCS/ECSM 电流源波形模型与增量 AOCV/POCV 统计偏差传播。

### 7.3 环内 IR Drop / EM 与 Antenna 闭合（`src/psm` + `src/ant`）

- **热启动增量 IR Drop（`src/psm`）**：基线 PR #63 已引入 SPD 求解器且 `PDNSim::analyzePowerGrid` 已支持 `use_prev_solution`。进一步缓存 PDN 电阻网络矩阵 $G$ 的符号与数值分解（Cholesky / AMG 预条件子），在 `gpl` 后期、`cts` 与 `rsz` 仅更新变更区域的电流源向量 $\mathbf{i}$ 并执行毫秒级热启动迭代求解，将 `inst_ir_drop` 写回 `FusionStore::analysis`，指导高翻转率时钟/数据缓冲器避开电源薄弱点，并支持向高电流走线自动申请加宽金属/双通孔（EM 预防）。
- **无锁增量 Antenna 前移（`src/ant` + `src/grt`）**：将 PR #30/#66 的无锁 `AntennaChecker` 与网几何缓存前移接入 `BonnRoute` GR 阶段，与 PR #34 的局部跳线（`light-antenna` jumpers）结合，在 GR 阶段即按层比率裕量自动规划上层跳线，减少 Post-DR 事后插二极管引发的布局与绕线震荡。

---

## 8. 异构计算架构与 AI / Agentic 控制面

### 8.1 按计算访存特征拆分 CPU / SIMD / 可选 GPU 异构执行

结合 [gpl-soa.md](gpl-soa.md) 与 [soa-speedup-diagnosis.md](soa-speedup-diagnosis.md) 的实测经验（P6 结论：**必须先把 CPU 算法与内存局部性做到极致，再对真正受限于浮点/带宽吞吐的热点算子引入可选 GPU 卸载**），明确算子分工矩阵：

| 计算模式特征 | 代表算子 | 推荐硬件执行后端 | 确定性与回退策略 |
| :--- | :--- | :--- | :--- |
| **规则网格 / 密集浮点 / 稀疏矩阵线性求解** | `gpl` 2D DCT/FFT 与 WA/密度梯度、RUDY 拥塞场、`psm` SPD/AMG IR Drop 求解、分层批量 MCMM STA 传播、批量 3D 粗网格 Maze 预搜 | **AVX-512 SIMD 多核 CPU**（默认） + **可选 CUDA/ROCm GPU 卸载**（仅对大规模设计 > 200k 实例启用） | CPU 路径为权威 `1T==NT` 参考基线；GPU 后端通过 `FusionStore` 连续页对齐列零拷贝传输，并须通过独立差分验收 |
| **细粒度动态图 / 组合搜索 / 事务回滚** | `syn` NPN 真值表与 ACD 布尔重写、`dpl` 棋盘格与局部行窗合法化、`rsz` 事务型 Move 调度、`BonnRouteDR` LPT/Ordered-Box 详细搜索、`cp_sat_placement` 局部精确求解 | **低延迟多核 CPU**（无锁/空间分块/冻结快照 Jacobi 并行） | 强制按 canonical ID 顺序提交；通过 `utl::ThreadPool` 统一并发上限，防止 OpenMP 与线程池超额订阅 |

### 8.2 第一性原理下的 AI 定位：内环快速代理 + 外环多保真探索

坚持**“AI 做预测与搜索引导，确定性求解器守物理与签核底线”**的架构分工：

#### 1. 内环快速物理代理模型（Fast In-Loop Surrogate）

在 `syn` 与 `gpl` 阶段，真实 DR 与 2.5D 签核耗时过高无法每步运行，但可以通过轻量化模型（Tile 级 CNN/UNet + 局部引脚子图 GNN，推理延迟 < 50 ms）预测后期物理真相：
- **输入特征**：直接从 `FusionStore` 零拷贝读取 RUDY 拥塞张量、Pin 密度图、Macro 边界距离场、PDN 阻塞掩码、单元类型分布与 `est` Tier 0 关键度图。
- **预测目标**：Post-DR **DRC 热点概率图**、**Pin-Access 失败风险图**、**SI Delta-Delay 风险图**与**动态 IR 热点图**。
- **注入方式**：转化为连续可微的辅助惩罚势注入 `gpl` 梯度，或作为权重系数 $\lambda_c / \lambda_p$ 注入 `syn` 映射与 `rsz` $\Delta J$ 代价评估；**任何代理预测都不会放宽最终确定性合法化、DRC 与 STA 签核检查**。

#### 2. 外环自动化探索与 Agentic Harness（基于 CoW 快照与统一遥测）

依托第 3.3 节的零拷贝内存快照与结构化 JSON 遥测（扩展 `utl::Metrics`），向 Python/C++ 暴露标准探索原语：

```python
# 面向贝叶斯优化 / RL / Agentic Harness 的高吞吐内存探索接口（概念草图）
snap_proto = design.snapshot("post_proto_place")

for candidate in explorer.propose_batch(n=8):
    design.restore(snap_proto)  # 毫秒级内存回滚，无磁盘 ODB 读写
    design.apply_recipe(candidate.knobs)  # 调整 Macro halo / 目标密度 / RS_SIZING / CCD 预算 / 层权重
    metrics = design.run_fusion_stage("place_opt_and_gr", fidelity="tier1")
    explorer.report(candidate, metrics)   # 结构化上报 WNS/TNS/Power/Area/GR-Overflow/PA-Risk

# 仅对 Pareto 前沿 Top-K 候选晋升至 Tier 3 详细布线与签核验证
```

通过**多保真度早停（Successive Halving / Multi-Fidelity Pruning）**，使外层自动化寻优或 Agentic 工程系统在分钟级完成多组 RTL 约束、Macro 布局、时钟策略与综合/P&R 配方的闭环 Pareto 搜索。

---

## 9. 分阶段工程演进路线图与验收门禁

基于 `china-qijizhifeng/OpenROAD` 现状（`1eea6049`），建议按四个可独立合入、可独立验收的阶段渐进式落地：

```mermaid
flowchart LR
    P1["Phase 1: 统一增量脊柱<br/>• odb::DeltaBus + ChangeSet<br/>• ord::FusionStore 共享列视图<br/>• ord::FusionTx (ODB+DPL+Est)<br/>• 修复 est::NetHash 确定性"]
    P2["Phase 2: 物理综合与融合 Place-Opt<br/>• syn 字级物理注解 + Proto-Place 闭环<br/>• gpl 可微拥塞/RS 时序场 + Mixed-Size<br/>• rsz 统一 ΔJ + 即时局部合法化<br/>• SkewLPSolver ↔ TritonCTS CCD 闭环"]
    P3["Phase 3: PA 协同布线与环内 Signoff<br/>• PA 冲突图前移进 gpl/dpl/BonnRoute<br/>• SI/Timing Track Assignment<br/>• BonnRouteDR ↔ FusionTx Patch Co-ECO<br/>• Tier 0-3 RC 自标定 + 环内 SI/IR"]
    P4["Phase 4: CoW 快照与异构/AI 探索<br/>• 页级 CoW 内存快照与回滚 API<br/>• 可选 GPU 热点卸载 (FFT/IR/Batch STA)<br/>• 内环 DRC/PA 代理模型<br/>• 外环多保真 Pareto 探索 Harness"]

    P1 --> P2 --> P3 --> P4
```

### 9.1 分阶段交付清单与目标模块

| 阶段 | 核心里程碑 | 涉及目录与关键交付物 | 核心依赖 |
| :--- | :--- | :--- | :--- |
| **Phase 1：统一增量脊柱** | 消灭跨阶段重复初始化、影子缓存漏同步与非确定性脏集 | `src/odb`（`DeltaBus` / `ChangeSet`）、`include/ord`（`FusionStore` / `FusionTx`）、`src/est`（有序 ID 脏集替换 `NetHash`）、`src/gpl`（收敛 `kernel_rows_dirty_` 至 `DeltaBus`）、`src/dpl`（轻量局部行窗 `dpl::Journal` 事务接口） | 无（直接基于 `master` 启动） |
| **Phase 2：物理综合 + 融合 Place-Opt & CCD** | 打破 `syn → mpl → gpl → dpl → rsz → cts` 单向瀑布 | `src/syn`（保留 Macro/ICG/Datapath 标签、`PhysicalNetAnnotation`、物理 NPN 映射与 Proto-Place 闭环）、`src/gpl`（连续拥塞/Pin 密度 FFT 势、RS 弧权时序势、Mixed-Size 联合布局）、`src/rsz`（统一 $\Delta J$、即时局部合法化、`acd_resynth` 作为 `MoveGenerator`）、`src/cts`（接收 `SkewLPSolver` $t_i^*$ 调度） | 依赖 Phase 1 的 `FusionStore`、`DeltaBus` 与 `FusionTx` |
| **Phase 3：PA 协同布线与环内 Signoff** | 消灭 GR→DR 崩溃与 Place→Signoff 时序鸿沟 | `src/drt/src/pa` & `src/drt/src/br`（PA 冲突图前移、`PatchEcoRequest` 回调 `FusionTx`）、`src/grt`（TA 升格为 SI/Timing 优化器、持续对偶价增量 GR）、`src/est` & `src/rcx`（Tier 0–3 自动标定、环内耦合 SI）、`src/psm`（缓存分解热启动 IR）、`src/ant`（GR 期前移） | 依赖 Phase 1 事务与 Phase 2 统一优化器 |
| **Phase 4：内存快照、异构卸载与探索闭环** | 赋能大规模多保真自动 PPA 寻优 | `include/ord` & `python/openroad`（CoW 内存快照与分支 API、统一结构化 `Metrics`）、`src/gpl/src/gpu` & `src/psm`（可选 GPU 热点卸载与 CPU 差分门禁）、代理模型推理接口与外环探索 Harness | 依赖 Phase 1–3 稳定运行与基准基线 |

### 9.2 标准化验收门禁（Acceptance Gates）

所有阶段合入均须在**分层基准集**上验证（避免仅凭 GCD/AES 小设计得出片面结论，延续 [optimization-handoff.md](optimization-handoff.md) 第 5.2.1 节与 P5 教训）：
- **基准设计集**：小规模回归（GCD、AES）+ 中大规模含 Macro 设计（`ibex_core`、`jpeg`、`ariane133` 含 SRAM Macro）+ 先进节点高密度/复杂规则设计（ASAP7、`large01`/`large02`、高利用率拥塞案例）。
- **统一验证环境**：单沙箱串行成对跑基线/候选（`OMP_PROC_BIND=FALSE OMP_DYNAMIC=FALSE`，无 `OMP_PLACES`，计时不挂载采样器，3 次交替取中位数，拒绝任何线程静默降档）。

| 门禁维度 | 验收指标 | 通过阈值 |
| :--- | :--- | :--- |
| **1. 功能与物理正确性** | 组合/时序逻辑等价性（LEC）、`checkPlacement`、`drt` DRC、LVS/Open/Short、Antenna | **100% 等价，0 非法布局，0 Post-DR DRC/Open/Short** |
| **2. 并发确定性** | 同平台 `1T` vs `8T` 坐标/朝向/Master 哈希与 WNS/TNS/HPWL | **默认路径逐比特一致（Bit-exact）**；显式非确定性实验开关不得影响默认路径 |
| **3. 前后段相关性（Phase 2–3）** | Tier 1 (Post-GR) 与 Tier 3 (Post-DR RCX) 的 WNS/TNS 偏差 | **关键路径延迟漂移 < 5%，无系统性符号反转** |
| **4. QoR / PPA 收益（Phase 2–4）** | 在不劣化总功耗/DRC 前提下，跨基准几何平均 WNS/TNS、总功耗、面积与最终线长 | **Phase 2–3 相比瀑布基线在 WNS/TNS 或 Energy-Delay Product 上显著改善，且无单一大设计严重回退** |
| **5. 运行时与内存开销** | 全流程 E2E 墙钟时间、峰值 RSS、事务回滚额外开销 | **Phase 1 内存增幅 ≤ 15%、E2E 不回退；Phase 2 消除 `RouteBase` 2×+ 回退冗余后大设计布局-优化总耗时显著下降** |
| **6. 构建与 CI 合规** | Bazel 构建与模块单测、ReadTheDocs Sphinx 文档构建、`git commit -s` DCO、`clang-format`、`src/sta/` 零非授权改动 | **全部 CI 绿灯** |

### 9.3 风险登记与缓解措施

| 风险项 | 影响面 | 缓解策略 |
| :--- | :--- | :--- |
| **SoA + ODB 双层内存膨胀** | 超大设计（> 1M 实例）峰值 RSS 升高 | `FusionStore` 按冷热列拆分，仅常驻热计算列（~48–64 B/inst）；冷属性（名称、属性字典）留在 ODB，Phase 1 同步建立峰值内存基准回归监控 |
| **与上游 OpenROAD / OpenSTA 合并冲突** | 长期跟进上游（如 Issue #65）的维护成本放大 | 新增融合层集中在独立命名空间/目录（`ord::fusion` / `docs/flasheda` / 独立 `OptimizationPolicy`），通过 `DeltaBus` 适配器与现有模块解耦，避免大面积散点侵入上游代码 |
| **连续多物理场权重震荡** | `gpl` 中拥塞势/时序势/密度势量纲失衡导致不收敛 | 采用量纲归一化（按各力范数比自适应调节 $\lambda_C, \lambda_T$）与步长守卫；所有新势场保留 opt-in 开关并与基线做多设计 Pareto 对比 |
| **局部合法化/Patch Co-ECO 引入死循环或时间膨胀** | `rsz` 内环单 move 耗时变长、或 DR Patch 反复抖动 | 对每个局部窗口/Patch 设定严格位移上限、访问计数上限（复用 `MoveCommitter::getVisitCount`）与时间预算；仅对 Top-$K$ 临界违例或顽固冲突触发高精度微调 |
| **跨 PDK 寄生标定漂移** | 某 PDK 拟合系数迁移至先进节点（如 ASAP7 vs Nangate45）失效 | 标定表按 `(dbTech*, corner)` 独立索引并由设计内实时样本自动拟合，绝不硬编码工艺常量 |

---

## 10. 参考资料与仓库索引

### 仓库内关联源码与文档索引

- **GPL 常驻 SoA 与诊断**：[gpl-soa.md](gpl-soa.md)、[optimization-handoff.md](optimization-handoff.md)、[soa-speedup-diagnosis.md](soa-speedup-diagnosis.md)
- **约束局部布局（CP-SAT / SAT 边界）**：[constraint-local-placement.md](constraint-local-placement.md)
- **原生综合 IR 与流程**：`src/syn/doc/ir.md`、`src/syn/src/synthesis.cpp`、`src/syn/src/flow/combinational_mapper_npn.cc`、`src/syn/src/flow/acd_resynth.cc`
- **事务与优化骨架**：`src/odb/src/db/dbJournal.h`、`src/odb/include/odb/dbBlockCallBackObj.h`、`src/rsz/src/Optimizer.hh`、`src/rsz/src/MoveCommitter.hh`、`src/rsz/src/LRSubproblem.hh`、`src/rsz/src/SkewBudget.hh`、`src/rsz/src/policy/ResourceSharingSizingPolicy.hh`
- **寄生、布线与分析模块**：`src/est/include/est/EstimateParasitics.h`、`src/grt/src/cugr/src/BonnRoute.h`、`src/drt/src/br/BrIncrementalCore.h`、`src/drt/src/br/DataStructures.md`、`src/cts/include/cts/TritonCTS.h`、`src/dpl/include/dpl/Opendp.h`、`src/rcx/include/rcx/ext.h`、`src/psm/include/psm/pdnsim.h`

### 学术与工业界核心参考

1. **Gester et al.**, *"BonnRoute: Algorithms and Data Structures for Fast and Good VLSI Routing"*, ACM TODAES 18(2), 2013; **Ahrens, Henke, Rabenstein, Vygen**, arXiv:2111.06169（最小最大资源共享全局布线、Sec. 2.5 容量模型与 Menger 增量详细布线）。
2. **Daboul, Hähnle, Held, Schorr**, *"Provably Fast and Near-Optimum Gate Sizing"*, IEEE TCAD 2018（资源共享/拉格朗日乘子门尺寸优化，对应 `ResourceSharingSizingPolicy`）。
3. **Lin et al.**, *"DREAMPlace: Deep Learning Toolkit-Enabled GPU Acceleration for Modern VLSI Placement"*, IEEE TCAD 2020（SoA 连续列存、CSR 线长算子与可微多物理场布局参考）。
4. **Synopsys Fusion Compiler / Cadence Genus + Innovus iSpatial 架构公开技术白皮书**：统一数据模型（UDM）、物理感知联合综合、并发时钟数据优化（CCD）与环内统一签核分析核心思想。
5. **ROAD (ISPD 2019)** / **SP&R (ASP-DAC 2020)**：局部路由与单元布局的有界 SAT/OMT 精确协同求解范式。
