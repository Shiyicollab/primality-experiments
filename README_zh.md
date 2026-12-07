# 素性判定实验：使用导航

本仓库对应论文中的两类反例搜索及三组运行效率实验。每类实验的英文说明给出
完整参数、运行命令、数据含义和复核方法。

| 目录 | 内容 |
|---|---|
| [counterexamples/construction](counterexamples/construction/README.md) | 按构造关系搜索反例，保留52,934个候选、4个反例及严格证书 |
| [counterexamples/bounded](counterexamples/bounded/README.md) | 对p、n、k限定范围，以及对N≤10^17进行完整有界搜索 |
| [benchmarks](benchmarks/README_zh.md) | 20,129次小参数穷举、10,080个规模与分层输入、30个大整数 |

建议使用Python 3.12。从GitHub下载ZIP并解压，或克隆仓库，然后在仓库目录运行：

```sh
python verify_archive.py
python counterexamples/construction/check_saved_examples.py
python -m pip install -r benchmarks/requirements.txt
python -B benchmarks/smoke_test.py
```

上述保存结果检查前，先从[发布页](https://github.com/Shiyicollab/primality-experiments/releases/tag/v1.0.0)下载三个数据附件到仓库根目录，并执行：

```sh
python -m zipfile -e construction-results-20261203.zip .
python -m zipfile -e benchmark-results-20261201.zip .
python -m zipfile -e bounded-results-20261203.zip counterexamples/bounded
```

第一条检查源码和说明是否完整；第二条独立复核4个反例；后两条安装效率实验依赖并执行
快速检查。完整复核、重新统计、重新计时是三个不同任务，详见各目录说明。
有界搜索还需要PowerShell 7.4或以上的`pwsh`及.NET 8或以上，不能用Windows自带的
PowerShell 5.1代替。构造搜索只用Python标准库。

完整有界搜索的逐例数据较大，单独提供`bounded-results-20261203.zip`附件；
下载后按有界搜索目录的说明解压并复核。仓库正文保留全部计算代码及说明；汇总、覆盖记录、证书、
三组效率实验的原始输入、计时数据和报告均包含在对应数据附件中。

新实验应使用新输出目录，不要覆盖归档数据。固定输入和种子用于复现数学结果，
不同机器的运行时间不会完全一致。随机算法六次未定仍记录为未定；有界搜索未发现
反例只适用于所列范围；确定性算法的搜索穷尽结论使用论文所述ERH假设。

效率实验附中文、英文PDF报告和LaTeX源码。运行算法不需要安装TeX；只有重新生成
PDF才需要TeX Live。引用实验时请保留仓库地址及对应提交号或发布版本。
