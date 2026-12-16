# 可直接运行的 LDMOS D5 验证算例

本目录把已经验证的中性数据补齐到版本管理，不再依赖本机的
`reference_staging/`、Sentaurus 安装或虚拟机。包含精确网格、掺杂、
AverageBox 传输权重、材料、双栅压合格零漏压种子和原生参考曲线。
原始商业工具二进制输出和参数文件未纳入；来源及逐文件 SHA-256 见
[provenance.json](provenance.json)，运行依赖合同见 [inputs.json](inputs.json)。

## 算例与默认值

- 10,241 节点、19,782 三角形；坐标 m，掺杂输入 cm⁻³，状态密度 m⁻³，
  电势 V、电流 A/μm。参考文件保留原始有符号漏极电流及零压记录，
  精确参考点由既有解析器提取。
- D5 等温经典漂移扩散，300 K，Vg=4/8 V，各 31 个精确漏压点，0–40 V。
  原 Fermi/BGN、掺杂与高场迁移率、SRH/Auger（关闭 Auger 生成）和离散口径
  原样保留；D5 不启用 IALMob、量子、自热或雪崩，不能代替 D4/D0 验收。
- 默认 UMFPACK、主 Newton 跨点符号分析复用、单线程环境。
  可按 UMFPACK、SparseLU、STRUMPACK、MUMPS、SuperLU_MT 的优先次序显式选择。
  指定后端必须在实际构建中可用，失败不会静默切换。
- 从合格的 Vg=4/8 V、Vd=0 V 种子开始。此入口不重跑栅压预偏置，
  也不把初始化时间纳入曲线时间。

## 运行

使用 MSYS2 UCRT64 Release，Python 3；既有 linked 驱动使用 Windows 进程计时 API。
从仓库根目录运行：

```powershell
$env:Path = "D:\msys64\ucrt64\bin;D:\msys64\usr\bin;$env:Path"
cmake --preset windows-ucrt64-release
cmake --build --preset windows-ucrt64-release --target vela_example_runner --parallel 2

# 快速输入检查，不启动仿真、不创建输出。
python scripts/run_templates_ldmos_reference.py --preflight --output build/reference_tcad/ldmos_preflight

# 双栅压各前 8 点（默认）；输出目录必须是新的。
python scripts/run_templates_ldmos_reference.py --output build/reference_tcad/ldmos_d5_first8

# 完整 62 点并执行原双栅压联合验收。
python scripts/run_templates_ldmos_reference.py --points 31 --output build/reference_tcad/ldmos_d5_full

# 显式选择另一已编译后端。
python scripts/run_templates_ldmos_reference.py --linear-solver sparselu --output build/reference_tcad/ldmos_d5_sparselu
```

入口沿用 [linked 驱动](../../../scripts/run_templates_ldmos_linked_d5.py)的电压推进、
失败恢复、逐行闭合及参考系门限；不做新的参数优化。
前八点只取得该区间数值资格，完整曲线才检查全部电流及双栅压联合指标。
网格、种子与材料哈希在执行前检查；每个已接受状态、原块门限、逐行门限和
KCL 在结束后独立审计。完整曲线的工程/最终判据来自
[既有评分器](../../../scripts/analyze_templates_ldmos_stage4_d5.py)，未修改。

输入回归：`python -m unittest tests.regression.test_ldmos_reference_fixture`。
生产种子和新建状态采用 `vela.state/2` HDF5，需要匹配的 numpy/h5py 环境。
原 CSV 种子已在逐字段转换验证及引用迁移后退役；`provenance.json` 中的
`source_csv_path` 是历史来源，不是运行依赖。曲线和掺杂仍使用 CSV。
输出与性能文件保留在忽略的 `build/` 内。历史完整曲线资格与本次默认值验证
分别记录于 [当前状态](../../../docs/validation/templates_ldmos_current_status.md)。

## sd-sim CTest

启用 `-DVELA_ENABLE_MOS_REFERENCE_CI=ON` 后，使用 SuiteSparse UMFPACK
和 `sentaurus_u2022_12` 物理常数配置编译 `sd-sim`。用
`ctest --test-dir <build> -R '^templates_ldmos_d5_idvd_sdevice$' --no-tests=error --output-on-failure`
运行。此入口从零栅压、零漏压初始化，分别预扫到 4 V 和 8 V，
然后对照各 31 个漏压点。漏压起步和上限沿用 linked 驱动的 2.5 mV
和 0.2 V，增长系数为 1.35。适配脚本从冻结网格和掺杂生成 GRD/DAT，
并通过显式数值选项加载相同的 AverageBox 传输权重。验收复用上述
最终双曲线门限，输出位于 `<build>/mos-sdevice-reports`。

此入口使用电势与浓度、Unit 缩放、全步 Newton、保正后下一轮省略迁移率导数
和整阱端口电流。数值配置选择 `cell_material`、`average_intersection`、
`material_local_box` 和 `box_partial_layer`。电子和空穴均使用边界切向投影与
饱和后迁移率的盒法加权。接触单元按配置保留完整电场。Poisson 电荷和
SRH/Auger 复合项分别选择材料局部盒体积分。原始 linked 输入和参考曲线保持不变。

两支冷启动在独立目录中并行运行，各用一个 UMFPACK 线程。按 Newton 次数
调步，外推失败时先用上一接受解在同一电压重试一次。该重试是本算例显式
启用的 Vela 选项。核对 `stage*_newton_attempts.csv` 时，同电压的两次试算
分别计入 Newton 开销，实际缩步才计作回退。保留 CMD 的 Fermi 统计映射。

该算例显式启用 `stabilize_population_extrapolation`。金属栅预扫使用不同于
上一接受态的外推初值时，首轮雅可比省略高场迁移率导数，残差仍使用完整
迁移率。后续更新恢复原有的 `after_protection` 规则。漏压扫描从完整
雅可比开始。两个阶段都可在外推停滞时提前退回上一接受态重试。初始化及
重试均不使用这项首轮近似。这是 Vela 的数值策略，尚未通过逐轮矩阵对照
确认 Sentaurus 是否采用相同的线性化方式。

此前的仅电子 `electron_box_partial_layer` 对照在 Linux Release 环境
直接运行本测试的 Python 驱动和 `sd-sim`，
两支从冷启动到 40 V 均通过联合验收。漏压段各接受 223 点（含零偏），
均无回退。与仓库参考曲线相比，4 V 和 8 V 栅压下的非零漏压最大电流
相对差分别为 0.009754% 和 0.007373%。栅压预扫单独计数，8 V 分支有 3 次回退。

## 运行入口默认值同步

`run_templates_ldmos_linked_d5.py` 与本 reference 入口均默认使用 UMFPACK、
持久 DC worker 和跨点线性分析复用。旧实验若需重现独立子进程/SparseLU，
须显式传入 `--linear-solver sparselu --no-worker --no-reuse-linear-analysis`。
既有 manifest 必须匹配实际选择的后端；历史结果及其资格不会被重写。
