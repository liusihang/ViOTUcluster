# 四路病毒发现流程的 Python 移植与效率优化计划

日期：2026-11-29。状态：已完成实现与参考输入验收。用户确认的新增要求为：尽量并行；公共蛋白后分叉；ESMCapsid-S 可在独立 GPU 主机运行和续跑；CPU 三路完成后导入 S 结果，再合并并进入 CheckV。

执行接口采用 `--stage prepare/cpu/screen/merge/all`。S 输入包仅携带 FAA、基因映射、contig 元数据与内容校验值；相对路径保证可搬移。CPU 阶段不要求 S 资产；GPU 阶段不要求 CPU 数据库。同机 all 阶段使用同一套接口。新增开发验证目录与旧验收目录分开，保留上一版结果作为比较基线。

实施结果：em 完整数据库 CPU 三路 → HPC 独立 S → 回 em 合并与 CheckV 通过；HPC 同机 all、结果一致性和缓存复跑通过。模型环境回归 121 项通过、1 个共享 C 扩展模块跳过，原生 CPU 环境 15 项通过并覆盖其中 7 项；最终总验收作业 3821794 为 COMPLETED 0:0。新旧 VS 固定输入三轮配对中位耗时 9.3236 秒与 1.4812 秒，输出表与 FASTA 一致。详细接口见 [shared-discovery.md](../shared-discovery.md)，完整证据见第一章 `软件验收_20261129/`。

## 目标与范围

ViOTUcluster 直接管理 geNomad、viralVerify、VirSorter2、ESMCapsid-S 四路的计算依赖、资源、输入和结果。移除本轮发现路线对 Snakemake、生成式 Snakefile、工具内部方法临时替换的依赖。分析范围仍是长度过滤后的 contigs 到 CheckV（含 CheckV 和既有后过滤）；不扩展到 C、binning、定量或其他下游。

底层继续使用 Pyrodigal-gv、PyHMMER、MMseqs2、DIAMOND，以及当前冻结的 RF、geNomad 和 S 模型。编排与数据流完整迁入 ViOTUcluster，模型、训练特征和判定定义按已验收版本保留。移植后的比较基准是统一 ORF 的已验收路线；它与各工具原版的独立基因预测路线分别看待。

固定顺序保持：四路各自通过集合取并集 → 按模式执行非病毒排除 → CheckV → 既有后过滤。

## 当前源码证据

本地开发目录：`/Volumes/sata2T/BBigPaperFinal/第一章/ViOTUcluster`，分支 `codex/esmcapsid-esm2`。2026-11-29 同步核查 em 已安装包源码，未修改安装目录或运行任务。

- `shared_tools.py:prepare_virsorter_workflow/run_virsorter` 生成 Snakefile 并调用 VirSorter2；这是当前发现路线中 Snakemake 的实际入口。
- `discovery.py:run_discovery` 先完成全部样本基因预测；每样本先完成 HMM 和 VV，再提交 geNomad 与 VS，并等这两个样本任务结束才继续下一样本；CheckV 位于所有发现任务后的全局等待点之后。
- `hallmark.py:run_hallmark` 已经按完全相同蛋白缓存评分，且整次运行最多加载一次 S；后续优化在此基础上进行。
- 公共 GFF 特征已经计算一次并通过硬链接供 VS 各组读取，不能把这部分当作尚未实现的新收益。
- em 的 VirSorter2 `classify.py`、`provirus.py`、`classify-trimed.py` 分别加载组 RF 模型；边界处理还会按 GFF 分块建立独立任务。
- `discovery.py:_native_step` 当前按整个工具参数判断是否重用。改变分类阈值时可能连同本可保留的注释结果一起失效，需拆开缓存层级。

## 迁移后的数据流

```mermaid
flowchart TD
    I["输入样本 contigs"] --> P["统一过滤、ID 和 contig 元数据"]
    P --> G["公共 Pyrodigal-gv 预测、翻译和坐标"]
    G --> GN["geNomad 注释、序列分类、前噬菌体、校准和汇总"]
    G --> S["S 常驻推理进程：精确去重、长度分批、评分回填"]
    G --> H["公共 HMM 搜索：每样本完整目标 ORF 集合"]
    DB["已建立的 VS + VV 去重 HMM 库"] --> H
    H --> RAW["原始命中和来源映射"]
    RAW --> VV["VV 特征和频率分类"]
    RAW --> VS["VS 公共特征、组特征、RF、边界与复评分"]
    G --> VS
    GN --> U["该样本四路结果齐备后取并集"]
    S --> U
    VV --> U
    VS --> U
    U --> E["按模式排除非病毒"]
    E --> C["选中 contig 和公共蛋白子集"]
    G --> C
    C --> CV["CheckV 原生 HMM、DIAMOND、污染和完整度"]
    CV --> F["后过滤、证据表和选中 FASTA"]
    S --> F
    R["统一 CPU、RAM、GPU 配额和任务队列"] -. 调度 .-> G
    R -. 调度 .-> GN
    R -. 调度 .-> H
    R -. 调度 .-> S
    R -. 调度 .-> VS
    R -. 调度 .-> CV
```

样本 A 满足四路结果条件后即可进入自己的 CheckV，不再等样本 B 的发现任务。geNomad 和 S 不依赖公共 HMM 的结果，基因输入可用后即可进入相应队列。逻辑上的四路并列与实际运行时的资源配额分别管理。

## 各路的移植方式

| 路线 | ViOTUcluster 接管的实现 | 继续复用的科学计算 |
|---|---|---|
| 公共输入 | 一次过滤、元数据、Pyrodigal-gv、FAA/GFF/基因表、ID 映射；按不同 DNA 有界并行；单一缓存写入者；按输入顺序还原结果 | 已固定的 Pyrodigal-gv 选模、翻译和原始坐标策略 |
| 公共 HMM | 统一模型和别名索引；一次数字化蛋白；搜索、分流与原始证据直接交给分类模块 | 当前 PyHMMER 搜索与阈值语义；完整样本目标多重集合 |
| viralVerify | 直接消费公共 HMM 命中；频率表预载；NBC 和非病毒类别直接输出 | 项目既有 PyHMMER 变体的重复 token、对数频率和阈值定义 |
| VirSorter2 | 特征构建、组分类、前噬菌体边界、剪切后复评分、结果汇总全部迁成可调用 Python 模块；删除发现路线所需 `.smk` | 原特征列顺序与数值定义、各组 RF 和 hallmark、原边界及评分规则 |
| geNomad | 用明确共享基因输入接口接入；直接组织其模块，分离注释、分类、校准和汇总的缓存；替代内部方法临时替换 | 原 MMseqs2、marker/序列分类、前噬菌体、融合、样本校准及汇总 |
| ESMCapsid-S | 保留一个常驻模型进程；按公共蛋白记录进入队列、清洗后精确去重、按长度和 token 预算分批；及时产生样本完成信号 | 现有冻结编码器、双分类头、预处理、精度策略和阳性阈值 |
| CheckV | 显式传入候选公共基因子集；直接组织四个原生质量模块及其依赖，复用有效结果 | 原 HMM、DIAMOND、污染/完整度/完整基因组判断和质量字段 |

geNomad 继续作为独立依赖保留自己的许可。移植上游脚本时记录源版本与原版权信息。上游算法包和外部高性能计算程序不需要为了去除 Snakemake 而重新实现。

## 计算效率的优先级

1. **解除无依赖的等待。** geNomad 与公共 HMM 并行；S 与 CPU 计算并行；多个样本按阶段推进；每个样本四路齐备即允许 CheckV 排队。
2. **统一资源分配。** 使用 Python 标准库实现范围明确的任务队列，按 CPU、可用 RAM、GPU 额度启动任务；限制 BLAS、RF 和 TensorFlow 等内部线程。一个重任务可以使用大部分 CPU，多个任务共存时分配配额，完成后释放。Slurm 只分配整次任务的资源，内部不用每个步骤再提交作业。
3. **减少模型和数据重复加载。** 每个进程所需的 RF/S 模型按生命周期复用；VS 的公共基因、GFF、HMM 命中解析一次，组相关的 hallmark 特征分别计算；相互独立的窗口批量评分，依赖逐步判断的边界搜索保持原顺序。geNomad 的模型生命周期改造在同结果验证后启用。
4. **减少小进程和中间文件。** 将 VS 脚本链改为内存中的表和数组传递；保留公共输入、原始命中、关键特征、分数和结果等可复核文件。不再为同一内容生成各组路径下的重复副本或逐脚本启动解释器。
5. **细化结果复用。** 原始注释和模型分数独立于最终阈值存储。仅改变合并/排除规则时复用四路证据；仅改变 S 阈值时复用两头分数；仅改变组或 VS 阈值时复用公共 ORF/HMM；CheckV 按实际候选输入复用其结果。

目前已测得的 HMM 模型去重比例为 1.46%，本轮不能再把这项已有收益作为重写的主要提速来源。旧控制输入的首次整链 434.714 秒、复跑 48.654 秒仅是可复核的参考基线，不代表真实样本速度或某一个步骤的耗时。

## 必须保持的计算语义

- S 可去重完全相同的清洗后蛋白，评分回填至每个 ORF/contig；公共 HMM 仍保留每个样本完整 ORF 多重集合及其 Z/domZ。
- HMM 模型来源、同分顺序、included/reported、VV 重复和未知 token 均保持当前定义。
- geNomad 样本校准仍按各自样本计算，不能为批处理跨样本合并估计组成。
- VS 的 RF 特征列、组差异、少基因分支、全长/部分区段分支、边界坐标和剪切后复评分全部在移植范围内。
- 公共坐标策略仍是已确认的原 contig 坐标；本轮不顺带更换环状处理策略。
- batch 形状优化需比较 S 数值误差及阈值附近的最终判定；不通过改变模型、精度或阈值换取速度。
- CheckV 自身的 HMM/DIAMOND 仍独立运行；本轮不把它无条件混入 VS/VV 的公共 HMM 搜索。

## 实施顺序和完成标准

1. **冻结比较输入与基线。** 使用已有控制输入，并补足阳性参考序列、细菌/质粒阴性、重复蛋白、零 ORF、多样本同名、不同长度及边界分支。保存现有路线的中间特征、原始分数、结果与分阶段时间；使用完整数据库开展可承受规模的比较。
2. **完整移植 VS。** 首先逐段比较公共特征、组特征、RF 分数、边界、复评分和最终表，再让新模块替代现有 Snakefile 路径。不能仅迁移整条 contig 的 RF 分类就视为完成。
3. **统一四路和 CheckV 接口。** 为 geNomad 和 CheckV 建立明确共享基因接口；移除工具内部方法临时替换；细化注释、分类、校准和后处理的复用范围；保留独立进程以隔离 TensorFlow、PyTorch 等运行环境。
4. **替换调度并优化。** 加入按真实依赖推进的样本任务队列、资源配额、S 批次组织和模型复用；先保证结果，再逐项测量改动的收益。
5. **验证并移除依赖。** 在没有安装 Snakemake 的新发现环境中执行完整四路到 CheckV；确认停止于约定范围，再删除这条路线不需要的规则和直接依赖，检查默认安装是否还被旧的 VirSorter2 包间接带入 Snakemake。

验收必须同时满足：

- 同输入下四路通过集合、非病毒排除、CheckV 候选和最终 FASTA 一致；中间关键特征、原始分数、边界和坐标逐项可比。连续值预先定义容差，最终离散判定保持一致。
- 新环境运行不导入、不调用 Snakemake，也不依赖已安装工具的私有 Snakefile。
- CPU 并发不超预算；受内存限制的重任务不会无约束叠加；GPU 由 S 推理进程使用。
- 改阈值、断点续跑、多样本推进与完全复跑各自只重算必要部分；错误任务不能被识别成完成。
- 在同一主机、相同资源与相同数据库上比较冷启动、已有模型/文件缓存和完整复跑，报告总耗时、分阶段时间、CPU 时间、峰值 RSS、GPU 显存与主要进程数；通过重复测量区分噪声和收益。

真实样本仍在下载时可以完成软件移植和参考输入的性能对照。真实样本到位后再评价其规模下的效率与发现表现；当前不承诺未经测量的提速倍数。

## 核查来源

- 当前本地 `ViOTUcluster/discovery.py`、`shared_tools.py`、`shared_rules/`、`shared_hmm.py`、`hallmark.py`。
- em `/home/em/miniconda3/envs/ViOTUcluster/lib/python3.8/site-packages/virsorter/rules/classify.smk` 及 `scripts/{classify,provirus,classify-trimed}.py`。
- [本项目固定版 VS 分类规则](https://github.com/liusihang/VirSorter2-pyhmmerAcc/blob/75e9b70143040243d0975c038b6caf3c416ee2e9/virsorter/rules/classify.smk)、[RF 分类实现](https://github.com/liusihang/VirSorter2-pyhmmerAcc/blob/75e9b70143040243d0975c038b6caf3c416ee2e9/virsorter/scripts/classify.py)。
- [geNomad 1.8.0 模块入口](https://github.com/apcamargo/genomad/blob/v1.8.0/genomad/cli.py)、[该版本许可](https://github.com/apcamargo/genomad/blob/v1.8.0/LICENSE)。
- `第一章/软件验收_20261128/Shared_Discovery_Verification.json` 和 `共享上游流程验收.md` 的已完成验收记录。
