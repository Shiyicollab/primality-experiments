# 三组素性判定效率实验

[English instructions](README.md)

本目录的代码与对应Release数据附件共同提供论文在 `R < B(F)` 范围内的三组完整实验。输入为
`N=2^s p^n R-1`，其中 `F=2^s p^n`，当 `F≡1 (mod 3)` 时
`B(F)=6F-1`，否则 `B(F)=6F-5`。要求 `p≥5` 为素数、`n≥1`、`s≥2`、
`0<R<B(F)`、`gcd(R,6p)=1`。确定性程序穷尽搜索后的结论使用论文所述 ERH 假设；
实际取得的素性证书另行检查。有限样本的计时不能证明渐近复杂度或普遍平均搜索长度。

## 先下载并解压实验数据

Git仓库保存代码和说明；完整输入、原始结果、统计表和报告放在
[v1.0.0发布页](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.0)
的 **`benchmark-results-20261201.zip`** 附件中。
[点击下载该附件](https://github.com/Shiyicollab/primality-experiments/releases/download/v1.0.0/benchmark-results-20261201.zip)，
保存到仓库根目录（包含 `benchmarks/` 的目录）。压缩包约23.8 MB，SHA-256为：

```text
f84a7bf1f3c4af42fd031bd90d5b3f4016b7124ac6fee184fd6f895694bf2f81
```

必须**在仓库根目录解压**，不要先进入 `benchmarks/`：

```sh
python -m zipfile -e benchmark-results-20261201.zip .
cd benchmarks
```

附件已经含 `benchmarks/...` 路径前缀，会得到 `benchmarks/data/`、`benchmarks/tables/`
和 `benchmarks/report/`。解压会覆盖同名文件，应使用新克隆目录，或先另存自己重跑的数据。
**以下所有命令均以数据已解压为前提**，包括快速检查 `smoke_test.py`、完整复核
`verify_results.py`、统计生成 `analyze_results.py` 和重跑目录准备 `prepare_run.py`。

## 安装与快速检查

建议 Python 3.12 和独立虚拟环境，完成解压后在 `benchmarks` 目录执行：

```sh
python -m pip install -r requirements.txt
python -B smoke_test.py
```

数值实验只需要 `gmpy2==2.3.2`，其他 Python 依赖均为标准库。无需作者电脑上的
任何路径或依赖目录。快速检查会重新生成全部 20,129 个小参数输入，逐例比较参数、
随机种子和参考标签，并比较纯 Python/GMP 两种后端，包括搜索 194 对的合数例。
它不修改归档计时。原测量环境为 Python 3.12.14、GMP 6.3.0、Windows 11、
Intel Core i7-14700；新机器的时间不应期待与归档数字完全相同。

## 样本如何组成

| 部分 | 参数实例数 | 素数实例 | 合数实例 |
|---|---:|---:|---:|
| 小参数完整穷举 | 20,129 | 2,404 | 17,725 |
| 规模与分层 | 10,080 | 1,666 | 8,414 |
| 大整数 | 30 | 15 | 15 |

小参数是所有 `p∈{5,7,11,13}`、`n∈{1,2}`、`s∈{2,3,4}` 的 24 个家族，
逐一枚举严格上界内全部互素的 R，不去小因子、不设置素合配额。对应 19,814 个不同的 N；
同一个 N 可以出现在不同的参数 p 下。全部输入为 5–26 位二进制整数，可用精确试除确定真值。

规模实验取目标位数 128、256、512、1024、2048、4096，每档 30 个家族。
其中20个家族使用 `p∈{5,17,101,1009}` 与 `s∈{2,3,4,8,16}` 的全部组合，
按目标规模选择 n；另10个家族使用 `n∈{1,2}` 与相同 s，再构造有精确证明的大素数 p。
大 p、小 n 的家族和输入都恰占三分之一。每个家族固定 F 后选56个 R：

1. 30个普通随机输入：均匀抽取合规 R，不去小因子，不限制 N 的素合数量。
2. 18个平衡输入：在 `[F/4,F/2)`、`[F,2F)`、`[5F,B(F))` 内分别随机抽取 R，
   排除含不超过10,000素因子的 N，再按 **N 的素合性** 收集三素三合。
3. 8个边界输入：B(F)以下最近的八个合规 R，不做随机抽样或小因子筛选。

这三部分各有5,400、3,240、1,440个输入，分别统计；未定数包含在素合数目中，不额外相加。

大整数分小 p/大 n、中间型、大 p/小 n 三类，每类五素五合。实际 N 为8,189–32,773位，
约32,768位的输入全部是合数，素数最大为16,386位。每类的六个配置和 R 区间见 `design.py`。
素数和合数都通过区间内均匀随机抽取 R、检查互素条件和唯一性、去掉不超过10,000素因子后收集。
合数由独立强 Miller–Rabin 见证确认，不人为指定共同因子；不使用被测算法的耗时、搜索长度、
退出分支来筛选。这是给定家族、区间、筛选条件和配额下的样本，并非所有大合数的均匀样本。

三部分共30,239个参数实例、29,924个不同整数。两种算法使用相同输入；三遍计时不增加样本数。
小参数主种子为20261130，其余为20261201；大合数选样使用独立的 `/composite-selection` 种子。

## 第一层：复核已有数据，不重新运行计时实验

```sh
python -B verify_results.py
```

检查三组输入数量、设计条件、参数 p 的递归 Pocklington 证书、N 的素性证书、合数证据、
原始时间与统计值、搜索对数，以及15个大合数见证。复核要求三组数据完整存在，结果写入
`data/verification.json`。大整数证书复核也需要一定时间，但不重测或替换计时。
`python -B check_implementation.py` 另提供小参数真值、Dickson递推、双后端和证书回归检查。

GMP可能素数筛选只用于收集候选，不作为最终素性证明。所有 PRIME 输出另用标量Dickson递推
检查主定理证书；合数具有真因子或明确强Miller–Rabin见证。独立检查均在算法计时以外。

## 第二层：从归档数据重新生成表格和报告

复核成功后执行：

```sh
python -B analyze_results.py
python -B build_figures.py
python -B build_report.py
python -B compile_reports.py
```

前三条生成 `tables/` 中的CSV/JSON以及 `report/` 中的图表和报告LaTeX。
最后一条编译PDF，另需TeX Live中的 `pdflatex`、`xelatex`、`ctex`、`pgfplots`、`placeins` 等。
仓库已提供PDF，不安装TeX也能阅读。**报告生成器的文字说明针对归档机器、日期和重复性诊断**；
新机器重测后可直接生成CSV汇总，但若要发表新报告，应同步修改这些环境说明，避免沿用旧文字。

## 第三层：在独立目录重跑计时

下列辅助程序只创建尚不存在的目录，复制代码、固定输入、设计和参数证明，
不复制已有测量值或旧机器环境记录：

```sh
python -B prepare_run.py --output ../benchmark-rerun
cd ../benchmark-rerun
python -B run_experiments.py run --suite small --repeats 3
python -B run_experiments.py run --suite scale --repeats 3
python -B run_experiments.py run --suite large --repeats 3
python -B verify_results.py
python -B analyze_results.py
```

应顺序执行，不要同时跑两个计时任务。新目录自动记录当前环境和UTC日期。
每条完整JSONL记录写入后立即刷新；重新执行会跳过已完成ID，可中断恢复。
不要在同一结果文件中混入不同机器或软件版本的计时。如果进程恰在写一行时被强制终止，
先备份文件，仅移除末尾不完整JSONL行后恢复。论文汇总与复核要求三次重复。
可选 `--backend python` 会另写纯Python结果；论文统计读取 `gmp` 结果。

需要重复性诊断时可额外运行 `python -B followup_timing.py`，它只重测三例固定规模输入，
记录到单独文件，不替换主数据，也不增加样本数。不要把它当作三组实验完整计时的一部分。

## 重新生成样本

若希望重做选样，从归档目录执行：

```sh
python -B prepare_run.py --output ../benchmark-regenerated --regenerate-inputs
cd ../benchmark-regenerated
python -B run_experiments.py generate --suite small
python -B run_experiments.py generate --suite scale
python -B run_experiments.py generate --suite large
```

然后执行三组计时命令。大素数选样可能明显慢于复核。默认保留参数素数证明缓存，固定所选 p。
若也希望重新搜索 p，应在这个新目录开始生成前移除其 `data/parameter_certificates.json`。
`pipeline.py` 可依次完成大整数和规模部分的生成、计时；小参数部分仍用上面的独立命令。
种子与规则固定，但依赖版本和可能素数筛选实现可能影响候选序列；归档精确输入是结果复现的基准。

## 时间与输出的含义

每个输入、每种算法测三遍，使用墙钟 `perf_counter_ns` 并同时记录CPU时间，算法顺序交替。
每遍随机数生成器重置到同一保存种子，因此是重复测量同一条最多六次的随机路径，
**不是十八次独立尝试**。仅当未定时继续随机选择，至多六次；六次仍未定就保存未定，
没有隐含的确定性回退。初始化种子在计时外，算法中的实际随机抽样在计时内。
输入生成、参数素性证明、独立验证、写盘和作图均不计入算法时间。

每例先取三遍时间中位数；分组表再对逐例中位数取中位数；大整数总时间是逐例中位数之和。
15个大合数中确定性算法13例较快，并全部明确判为合数；随机算法15例六次后均未定。
15个大素数则全部是随机算法较快。建议在论文条件和ERH假设下，明确判定任务可优先使用确定性算法；
这不是对所有大整数的普遍速度结论。机器没有固定CPU频率或核心，完整三遍数据用于展示实际波动。

代码按主定理使用下标 `P_{L/(4p)}(x)=2*z0`、`P_{L/4}(x)=2*v0`。
确定性搜索按字典序访问，跳过的候选也计入“搜索对数”；穷尽出口保存为 `COMPOSITE_ERH`。
有限实验没有达到穷尽出口，不说明该出口不可能。

## 数据位置

* `data/*_inputs.jsonl`：精确输入、种子、参考证据。
* `data/*_gmp_results.jsonl`：输出、证书、分支、搜索次数、三遍原始时间。
* `tables/small_inputs.csv`：20,129例；`small_families.csv`：24家族；
  `small_summary_by_p.csv`：按p汇总，其中p=0为全体。
* `tables/large_timing_compact.csv`：30例简明时间表；`large_inputs.csv`：包含完整大整数。
* `report/experiment_report_zh.pdf`：完整中文说明；`experimental_section_standalone.pdf`：英文实验节。

CSV中的p、R、N、种子等大整数必须按字符串读取，不能让电子表格转换成浮点数。
JSONL保留精确整数；`R_over_F`只是显示近似，严格上界应以整数 `B_minus_R>0` 判断。
发布整理保留数学算法和六个原始输入/结果JSONL文件不变；只整理依赖入口、当前环境记录、
独立重跑目录、快速检查和缺失数据时的复核报错行为。
