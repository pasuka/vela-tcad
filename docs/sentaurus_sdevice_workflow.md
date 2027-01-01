# Running SDevice command files with `sd-sim`

2026-10-23 CLI 更新：新首选入口为 `sd-sim [选项] <cmd>`；`vela device [选项] <cmd>`
保留兼容。新源码不自动继承既有发行包的验收资格；后续安排见
[CLI 更新计划](superpowers/plans/2026-10-23-sd-sim-cli-plan.md)。

当前用户入口与资格见[交付指南和支持矩阵](sdevice_delivery.md)。D0–D4 已于 2026-10-23 收口：
[D1–D3](validation/sdevice_delivery_revalidation_2026-10-22.md)完成发布差分、同输入 cmd/JSON
数值对照、Windows/Ubuntu 26.04 新包验收；[D4](validation/sdevice_delivery_d4_2026-10-23.md)
完成 T470p/C560 的原包入口与短算例验证。新包绑定运行时 `6a56593b`，完整身份与哈希见交付指南。

本文保留字段、CLI 和输出契约；历史 WP0–WP14 完成记录是各自具名输入的证据，不意味着任意
SDevice deck 可运行。PN2D 当前完整数值资格、其他输入的 check/拒绝资格及安装库原版
NonLocalPath/R2/R3 独立研发范围以交付支持矩阵区分，历史报告中的“下一步”不作为发布前置。

## 1. 契约文件索引

| 契约 | 文件 | 生产者 → 消费者 | 状态 |
| --- | --- | --- | --- |
| C1 执行 IR v2 | `schemas/vela.sentaurus_execution_ir.v2.schema.json` | WP1 → WP3/WP4/WP5 | 冻结 |
| C2 网格包 | `schemas/vela.mesh_qualification.v1.schema.json` + 现有 `mesh.json`/`doping.csv` 契约 | WP2 → WP4/WP5 | 冻结 |
| C3 材料文件 | `schemas/vela.templates_ldmos.materials.v1.schema.json`（WP3 不另设别名，见第 2.4 节） | WP3 → WP4 | 沿用现有 |
| C4 stage 计划 | `schemas/vela.stage_plan.v1.schema.json` | WP4 → WP5/WP8 | 发射器已交付 |
| C5 求解器协议 | `docs/config_schema.md` + `configs/schema/vela-simulation.schema.json` | WP6 → WP4/WP5/WP8 | WP6 已交付 |
| C6 输出文件契约 | 本文第 3 节 | WP8/WP6 → WP10 | 冻结 |
| C7 产物清单 | `schemas/vela.reference_artifact_manifest.v1.schema.json` | WP9 → WP10 | 冻结 |
| C8 CLI/退出码/消息目录 | 本文第 2、4 节 | WP0 → WP5/WP7/WP12 | 冻结 |
| C9 启动器协议 | 本文第 2.3 节 | WP7 → WP5 | 启动器与 zipapp 已交付 |
| C10 sidecar | `schemas/vela.sdevice_sidecar.v1.schema.json` | WP0 → WP4 | 校验与合并已交付 |

校验工具：`python scripts/vela_sdevice/schema_validator.py <schema> <json>...`
（纯标准库的 draft-07 子集校验器；安装了 `jsonschema` 时单测会交叉比对两者结论）。
解析器（WP1）：`python -m vela_sdevice.cmd_parser <deck.cmd>`（`PYTHONPATH=scripts`）打印 IR v2 并以
`verdict.exit_code` 退出；库接口 `vela_sdevice.cmd_parser.parse_cmd_file/parse_cmd_text`。
夹具：`tests/fixtures/sdevice/`（索引 `fixtures.json`，比较规则见第 5 节）。
契约单测：`tests/regression/test_sdevice_contracts.py`（CTest 名 `sdevice_contracts`）；解析器单测
`tests/regression/test_sdevice_cmd_parser.py`（CTest 名 `sdevice_cmd_parser`）。

## 2. CLI 与退出码（C8）

### 2.1 调用形式

```text
sd-sim [选项] <name_des.cmd | name_des | name>
vela device [选项] <name_des.cmd | name_des | name>
```

命令文件解析顺序：字面路径存在 → `<name>.cmd` → `<name>_des.cmd`。未给命令文件或要求从标准输入
读取 → 用法错误（退出码 2）。工作目录 = 命令文件所在目录；`File{}` 内相对路径相对该目录。

已提供的入口：`-h/--help`、`-v/--version`、`-q`、`--exit-on-failure`、
`--threads <int>`、`--verbose`。部分能力：`-i` 仅运行第一个发射阶段，尚未证明等同原生
初始解保存；裸 `-P` 仅导出 Vela 随包 `models.par`，不是原生完整材料参数库。

以下选项已注册为预留接口，帮助中标记尚未实现。调用时向 stderr 输出 E202、功能名称与
`not implemented yet; reserved for future development. No simulation was started.`，
退出码为 2，不读取命令文件、启动仿真或创建仿真输出：

| 选项 | 尚未实现的功能 |
| --- | --- |
| `-d` | Jacobian/RHS 调试导出 |
| `-n` | 隐藏 Newton 日志；不再作为 `--check` 的别名 |
| `--max_threads` | 线程上限；不再作为 `--threads` 的别名 |
| `-L`、`-L:<材料/界面>`、`-L:All` | 分材料参数库导出，含组分变体 |
| `-P <cmd>`、`-P:<材料/界面>`、`-P:All` | 按输入或材料选择导出参数，含组分变体 |
| `-M`、`-S`、`-r` | 区域组分参数、SiC 参数及从材料库读取的导出模式 |
| `-ver`、`-rel`、`-versions` | 已安装版本／发行版选择与列举 |
| `--tcl`、`--xml` | Tcl 执行、附加 XML 日志 |
| `--field-names`、`--parameter-names`、`--compiler-version` | 字段及 PMI 索引、可扫描参数、编译器信息 |

预留检查先于 `-v`、`-P`、`--check`；`-h` 仍正常显示帮助。未知选项仍拒绝，不能静默忽略。
迁移旧命令：输入检查使用 `--check`；设置线程数使用 `--threads N`。
Vela 自有选项：`--check`、`--allow-lossy`、`--keep-intermediate/--no-keep-intermediate`、
`--vtu-binary`（默认）、`--vtu-ascii`、`--plot-final-only`、`--diagnostic`。
Use repeatable `--diagnostic terminal-balance`, `--diagnostic continuity-balance`,
`--diagnostic transport`, `--diagnostic newton-history`, or `--diagnostic solver-history` to request reports. Terminal and continuity
reports default to all declared electrodes when no contact list was provided.

For a classical, voltage-driven silicon diode with one thermionic Schottky
contact and one Ohmic contact, Vela selects Unit potential/density coordinates
and uses `Math { Digits ErrRef(...) }` for its population update criterion.
The qualified path uses constant mobility and basic SRH, with no circuit,
load stage, or density gradient. It records the strategy in `decisions.json`.
The CMD step controls drive Newton-iteration-based continuation. The update
criterion does not imply native RHS norm equivalence. In this fixed-voltage
Schottky path, an effective `NotDamped` below the carrier stage's
`Iterations` selects Vela's Bank-Rose Algorithm Global. `Coupled` values
override `Math`. An explicit non-unit `LineSearchDamping` on that same
carrier stage conflicts with this selection and returns E120. The original
Poisson initialization retains its own policy. Request
`--diagnostic solver-history` to record accepted damping and trial counts.

At 300 K, Schottky contacts specified by a work function in homogeneous
Boltzmann silicon use the temperature-adjusted affinity and the intrinsic
reference derived from the densities of states. The same reference applies
with no bandgap narrowing. With explicit Bennett-Wilson narrowing, the
importer also maps `Bandgap.Bgn2Chi`. The contact boundary evaluates the
narrowing from local total impurity for the electron and hole injection barriers.
The same population strategy covers a classical silicon voltage sweep with
three Ohmic contacts, Fermi statistics, OldSlotboom, Masetti mobility,
doping-dependent SRH, and ordinary Auger recombination. For this combination
the emitted Auger source uses the classical excess product. Current targets,
series circuits, density gradient and impact ionization use their own paths.

For the staged classical Si/SiO2 IGBT voltage path, `sd-sim` resolves
`LineSearchDamping` and `NotDamped` from the current `Coupled` statement,
then `Math`, then the Sentaurus defaults. An undamped voltage stage emits
`solver.line_search=false`. The reduced Poisson + Electron initialization
retains its own damping controls. A non-unit `LineSearchDamping` on a stage
outside the Bank–Rose path selects Vela merit backtracking and records W201
for the difference in damping rules. Use `--check` to inspect the stage decks
and `decisions.json` without solving.

Use `sd-sim --adaptive-population` to try an ordinary classical voltage
sweep first. This opt-in policy requires an uninterrupted sequence of
double-precision legacy Newton stages starting from initialization.
Select `potential_density` and `unit` in the deck. Explicitly enforced
checks, restored starts, circuit and current controls, break criteria,
quantum corrections and avalanche are outside the policy.

Initialization and continuation use the same source-aware defaults for
missing thresholds. The carrier row test uses `eps_row=0.001`,
`scale_floor=1e-30`, `min_source_scale_fraction=0` and
`min_source_scale=1e-18`. The global check uses `tolerance=0.01` and
`source_floor=1e-14`. Explicit thresholds take precedence. Supported
regional silicon decks retain their CMD/PAR parameters and may supply
`carrier_row_convergence` and `global_continuity_closure` in the numerical
sidecar. Existing restrictions on supported regional models still apply.

The ordinary trial records both checks. After each successful stage, the
driver inspects every accepted point. A local violation or a failed global
closure triggers a single restart of the entire chain with compensated
population state and both checks enforced. Absolute closure below the
source floor alone does not trigger replay. The same restart is available
when the ordinary runner exits with code 1 before the goal and its final
CSV row confirms a coupled Newton line-search rejection or exhausted
iteration budget. This recovery runs before `ExitOnFailure`. A missing
diagnostic, an unrelated failure or an incomplete compensated sweep fails
the run. Only a complete selected chain publishes curves.

Inspect `adaptive_population` in `run_manifest.json` for the selection,
trigger stage, bias and residual norms in Poisson, electron and hole
order. A continuity trigger identifies the accepted point. A Newton
trigger reports the rejected CSV row (zero-based), reason, iterations
and number of accepted points. Use `--compensated-population` on its
supported devices to skip the ordinary trial.

PN2D's explicit compensated population path derives the existing atomic
avalanche bundle for its qualified OldSlotboom, Masetti and Van Overstraeten
GradQF combination on a non-obtuse mesh. The default `sd-sim` entry point
also recognizes the two qualified obtuse GRD/DAT reference inputs with their
pinned CMD and PAR. They select the separate compensated assembled-edge
bundle and record the matched input in `pn2d_obtuse_qualification` in the
run manifest. Compensated PN2D avalanche on other obtuse meshes returns
E407 before running the solver. The C++ defaults and PN2D IV remain
independent of this avalanche choice.

The classical Fermi silicon/oxide voltage sweep with a single series contact,
OldSlotboom, Masetti/Enormal/GradQF mobility and GradQF avalanche uses the
qualified BVMethods Tri3 operator. Its execution CMD lists the supported
basic fields explicitly. The built-in case requests solver history on the CLI.

The run manifest records the CLI argument list, physical-constants profile
and SHA-256 of the supplied CMD, parameter and grid inputs. The raw CMD hash
preserves line endings. The existing normalized CMD hash remains in the
stage plan and exported field metadata.

### 2.2 退出码

| 码 | 含义 | 消息编号段 |
| --- | --- | --- |
| 0 | 流程完成（含无 `ExitOnFailure` 时某 stage 未达 Goal） | — |
| 1 | 输入致命错误（解析、不支持的命令/模型、预处理指令） | E1xx |
| 2 | 用法错误 | E2xx |
| 3 | 输入文件缺失或未声明 | E3xx |
| 4 | 校验失败 | E4xx |
| 5 | 求解失败 | E5xx |
| 6 | 输出写入失败 | E6xx |
| 7 | 并发冲突 | E7xx |
| 8 | 被外部中止 | E8xx |

取得工作目录锁后的每个非 0 退出同时写 log 尾部 `[FATAL]` 摘要与
`<stem>_vela/fail_report.json{stage,message_id,message,details,exit_code}`。
未取得锁时保留持有者文件；命令文件定位和 argparse 用法错误发生在创建本次工作目录之前，只写 stderr。
CLI 输出和用户日志均为 UTF-8，包括 Windows 本地化系统错误详情。

### 2.3 启动器协议（C9，WP7）

`vela device <args>` → 子进程 `<python> bin/vela_sdevice.pyz device <args>`，cwd 不变，退出码透传。
`sd-sim <args>` → 子进程 `<python> bin/vela_sdevice.pyz sd-sim <args>`，使用直接运行解析器；
用户无需写 `device` 子命令。两个启动器共用 Python 包、运行时及环境变量。
`<python>` 查找顺序：`VELA_PYTHON` → `bin/python/` → PATH 中 `python3`/`python`（≥ 3.10，log 警告）。
Windows 用宽字符 API 透传参数；`bin/` 前置到 `PATH`。

CMake 默认构建生成 `<build>/bin/vela_sdevice.pyz`；`vela` 目标依赖该打包目标。每次构建重新记录当前 Git 提交。
zipapp 包含标准库之外的四个仓库模块（`sentaurus_parameter_ir`、`sentaurus_parameter_map`、
`compare_sentaurus_tdr_tdx`、`convert_tcad_export`）、默认材料库、schema 和版本记录；运行不依赖源码目录或第三方 Python 包。
`VELA_BIN` 可覆盖 runner/importer 目录；默认查找 zipapp 目录及其父目录，再查 PATH。
`VELA_EXAMPLE_RUNNER` / `VELA_SENTAURUS_IMPORT` 可指定对应工具。

在 UCRT64 环境的仓库根运行：

```powershell
.\build-release\vela.exe device -h
.\build-release\vela.exe device -v
```

构建与分发步骤见[打包指南](sdevice_packaging.md)，实际输入与 `--check` 示例见第 2.10 节。
随包 Python 清空 `PYTHONPATH`/`PYTHONHOME`、禁用用户 site 与新 bytecode cache；Windows
`python312._pth` 为标准库 zip、`.`、`..`。Linux 目标仅为 Ubuntu 26.04 x86_64。
跨主机 worktree 构建用经过 Git 核实的 `VELA_SOURCE_REVISION`，不能以 `unknown` 发布。

### 2.4 材料发射器（C3，WP3）

库接口 `vela_sdevice.materials.emit_materials(par, active_models, temperature_K, mesh_materials,
electrode_materials=(), allow_lossy=False, band_edge_sensitive=False)`；命令行
`python -m vela_sdevice.materials --par <file> --ir execution_ir.json --materials Si SiO2 --out <dir>`。
输出 `materials.json`（C3；`schema` 恒为 `vela.templates_ldmos.materials.v1`，C++ 装载器只接受该 id，
因此不发布通用别名）与 `materials_report.json`（`vela.sdevice_materials_report.v1`：每个参数的
矩阵状态、来源文件/行、`origin ∈ {user_material, user_global, vela_default}`；`solver_parameters[]`
把 Masetti/Scharfetter/OldSlotboom/van Overstraeten/HighField 参数按矩阵 `target` 换成 SI 值交给 WP4；
`electrodes[]` 给出 `Electrode{Material=}` 的 `Bandgap.WorkFunction`；`inert[]`/`lossy[]` 列出被判定
无效果或有损的参数及理由）。

C3 的单位由自身 schema 与 `unit_system` 定义；装载到 `format_version: 2` deck 时不做 deck 键名转换。
它仍接受原生 `_cm3`、`_cm2_V_s` 键并拒绝混用 `_m3` 等未声明的键。

规则：

- 激活模型来自 C1 `physics.effective[].key`（`vela_sdevice.materials.active_models_from_ir`），映射到
  `scripts/sentaurus_parameter_map.py` 的模型名；参数状态由该矩阵给出，发射器只评估冻结定律。
- `share/vela/materials/models.par`（`scripts/generate_default_models_par.py` 生成，即 `vela device -P` 的输出）是默认库：
  Silicon 采用与 Sentaurus 默认参数集相同的文献值（Green 1990 带隙/态密度质量、Masetti 1983、Canali 1975、
  Scharfetter、Dziewior–Schmid Auger、Slotboom–de Graaff 1976、van Overstraeten–de Man 1970、Wettstein 2001），
  Oxide/Nitride 采用仓库已对齐的 Sentaurus 介电参数（ε 3.9/7.5，E_g 9/5 eV，χ 0.9/1.9 eV）；发射器支持的每个模型在库中都有节。
  Vela 不能表示的 Sentaurus 默认值改为 Vela 自身定律（`ConstantMobility.Exponent=2.2,2.2`，无 `mutunnel`，`Auger.H=0`，
  `HighFieldDependence.betaexp=vsatexp=0`）。用户 `.par` 未给出的节/参数逐参数回退到该库并记 `origin=vela_default`；
  网格材料在两者中都没有 → E403；激活模型所需的节在两者中都缺失 → E404 `(missing_section)`。
  WP13 已将 C++ `MaterialDatabase` 内置 Si/SiO2 对齐到该库无 BGN 的 300 K 标量快照
  `share/vela/materials/default_materials.json`；无材料文件 deck 和部分材料覆盖中省略的字段使用这些默认值。
  `vela device` 始终经由材料文件。对齐不激活 BGN、量子或其他模型，也不修改现有温度律：C++ 内置
  `Material::atTemperature` 保持固定带隙、态密度 ∝ T³ᐟ²、迁移率 ∝ T⁻²·²，不能据此声称其他温度与 `.par` 发射器等价。
- 半导体标量：`Eg(T)` 为 Varshni；`Nc/Nv` 用 Formula 1 质量律与 `2(2π m kB T/h²)^{3/2}`（CODATA 2018，与
  `include/vela/core/PhysicalConstants.h` 一致）；`ni = sqrt(Nc Nv) exp(−(Eg(T)+dEg0)/2kT)`，`dEg0(OldSlotboom)`
  只在 OldSlotboom 激活时折入 `ni`，不进入 `bandgap_eV`；`mun/mup` 取 `ConstantMobility.mumax`。
- 绝缘体只需 `Epsilon`（可带 `Bandgap`）。通用 PAR 导入按区域、材料、用户全局、默认材料库的顺序逐参数查找。
  `Region=` 的活动参数须能在网格上唯一定位。300 K 纯硅三角网格的经典 Newton 路径支持分区设置常数或 Masetti 迁移率、Canali 高场饱和、普通或掺杂依赖的 SRH 寿命、Auger 系数及 vanOverstraetendeMan 的 a(low/high)、b(low/high) 和 E0。每区 E0 的电子、空穴值须相同。
  其他活动参数在同一材料内须一致。区域不明、未支持的参数差异或活动接口参数均报 E404。
  CMD 的区域模型须覆盖全部硅输运区域，可按区选择迁移率、掺杂依赖 SRH、Auger 和 [Avalanche](config_schema.md#regional-impact-ionization)。启用雪崩的各区须共用 GradQuasiFermi 或 ElectricField 驱动方式。见[作用域示例和适用范围](config_schema.md#independent-silicon-regions)。
- `approximated` 需 `--allow-lossy`；`unsupported_*`/`unmapped` 致命。发射器对以下矩阵行做有据可查的“无效果”
  降级并写入 `inert[]`：`Bandgap.alpha2=0`、`beta2`（alpha2=0）、`EgMin=0`、`dEgMin`（EgMin=0）、
  `Bgn2Chi`（无带边敏感接触/异质界面时；`--band-edge-sensitive` 保持有损）、`ConstantMobility.mutunnel`
  （无隧穿模型）、`ConstantMobility.Exponent`（两载流子均为 2.2，或 T=300 K）、
  `HighFieldDependence.betaexp/vsatexp`（T=300 K）；`Auger.A/B/C` 在冻结温度上精确合成为常数。
- 已知偏差：历史参考 `pn2d_sentaurus2018_iv_materials.json` 的 `ni=1.4638914958767616e10` 无法由任何记录在案的
  公式复现（最接近 −2.7e-4），发射器以闭式公式为准并在测试中以 5e-4 核对。WP13 内置 Si 的 `ni`
  由 `Nc/Nv/Eg` 推导；Catch2 在 SI 与 TCAD 内部单位下以 1e-12 相对容差核对全部标量与快照。

单测 `tests/regression/test_sdevice_materials.py`（CTest 名 `sdevice_materials`）。

### 2.5 栅接触参考能级（C4 发射规则，WP4a）

手册 Eq. 104 `ψ = φ_F − Φ_MS` 与 Vela `metal_gate`（`ψ = bias − work_function_eV`）共用本征半导体参考能级，
映射精确（平带电压夏具偏差 2e-16 V，见
[栅接触核对](validation/sdevice_gate_contact_reference_2026-09-29.md)）：

- `Electrode{ Barrier=Φ_MS }`（缺省 0）→ `contacts[]: {type:"metal_gate", work_function_eV: Φ_MS}`；
- `Electrode{ WorkFunction=Φ_M }` → `work_function_eV = Φ_M − (χ + E_g(0)/2 + (kT/2)·ln(N_c(T)/N_v(T)))`，参数取 C3 中参考半导体（Si）的值；
- `Electrode{ Material="X" }` → `Φ_M` 取 WP3 报告 `electrodes[].work_function_eV`（`.par` `Bandgap{WorkFunction}`），再按上条换算；
- `Material="Silicon"(N=...)` 多晶硅栅与氧化层固定电荷不在本规则内（WP4 处理）。

WP14 的 T-2022.03-SP2 原生控制确认：栅 WorkFunction 参考使用零温带隙与运行温度 DOS，
当前参考为 `4.633743995291464 eV`，五组原生/Vela 平带差异约 0.26 μV，低于原 1 mV 门限。
物理本征功函数仍是使用 300 K 带隙的 `4.611003610676079 eV`；2026-10-02 认可的该输入
保留为非零偏移控制，转换结果为 `−0.02274038461538463 eV`。旧 `4.6228018936 eV` 输入
也保留为诊断。材料带隙/ni 和 Schottky 的绝对功函数没有改变。
原生证据与适用版本见[本轮核验](validation/sdevice_followup_2026-10-06.md)。

### 2.6 求解器新增键（C5，WP6）

`format_version: 2` deck 的 `sweep` 块新增（定义与默认值见 `docs/config_schema.md`）：`vtk_format` (`legacy`|`vtu`)、
`vtk_fields`（TDR 数据名，`Name` / `Name/Vector`）、`vtk_binary`、`vtk_bias_points`（必经点，1e-12 V 落点，不改变
其它自适应点）、`csv_all_contacts`（每接触 `contact_<name>_{electron,hole,total}_A_per_um` 列），以及
`breakdown.current_{abs,min,max}_A_per_um` + `breakdown.current_contact`（电流终止判据，所有 sweep 模式；触发点的
`criterion` 为 `current_abs|current_min|current_max`，CSV 增加 `stop_criterion`/`stop_current_A_per_um` 列）。
`.vtu` 字段目录与单位由 `tdrFieldCatalogue()`（`include/vela/io/VtuWriter.h`）定义；不可提供的请求字段记入
`DCSweepPoint::skippedVtkFields` 并写 runtime log `vtk_fields_skipped`，由 WP5 转为 W202。

WP6.1 增加可选 `sweep.vtk_field_data` 对象：ASCII 标识符键、字符串或有限数值；拒绝布尔、嵌套值和内置键重名。
例如 `{"CmdSHA256":"abc","Stage":1,"t":0.25}` 原样写入 FieldData。提供该对象时 runner 另写
`GoalReached`/`goal_reached`（本段目标到达为 1，否则 0）以及被扫电极的内外电压；未给 `t` 时按本段电压区间
计算，Current 模式按实测初始电流到最终电流目标计算。二进制 VTU 的 FieldData 同样可读；不提供该对象保持原有输出字节。

### 2.7 stage/deck 发射器（C4/C10，WP4）

库模块 `vela_sdevice.deck_emit` 只消费 accepted C1、C2 网格资格报告与 WP3 材料报告；不读 cmd 文本、不运行求解器：

```python
emit_stage_plan(ir, *, mesh_qualification, materials_report, work_dir,
                cmd_basename, cmd_sha256, options=None, sidecar=None)
# -> StagePlanResult(stage_plan, decks, decisions)
rebase_stage(result, stage_index, reached_voltages_V)
write_stage_plan(out_dir, result)
```

`EmitOptions` 包含 `exit_on_failure`、`threads`、`plot_final_only`、`vtu_binary`、
`keep_intermediate`、`allow_lossy`。`write_stage_plan` 先校验再写 `stage_plan.json`、
`simulation_stageNN.json` 与 `decisions.json`。路径为交给 WP5 暂存的 ASCII 基名。
独立 CLI（从仓库根设置 `PYTHONPATH=scripts`）为：

```text
python -m vela_sdevice.deck_emit --ir execution_ir.json --mesh-qualification mesh_qualification.json --materials-report materials_report.json --out device_vela
```

- 独立 Poisson、完整 Poisson/Electron/Hole 联立求解和各次 Quasistationary 按命令顺序执行。
  只有开头用于初始化、紧邻完整联立求解且没有独立输出的 Poisson 才可并入下一段。
  重复的完整 Coupled、带 Save 或 Plot 的初始解以及后续 Poisson 各有自己的阶段。
  单载流子初始化和 eQuantumPotential 沿用各自已支持的配置范围。
  扩展精度 `sti_population_bv_v1` 另保留既有的三条连续初始化命令
  `Poisson` → `Poisson Electron` → `Poisson Electron Hole`。仅在开头、前两条无独立输出、
  中间无指令时，它们共同产生一个平衡阶段。该阶段用 Poisson 初值启动完整联立求解，
  不生成独立的电子解，`solve_resolution.json` 标记
  `initialization_policy=poisson_seed_then_full_dd`。
- 后段通过 `sweep.initial_state_file` 与 `write_state_file` 串接 HDF5。
  Save 命名本段状态并记录最后一个接受点。Load 通过 `frozen_state` 回到对应 Save，
  恢复实测电极偏置、电流控制模式与目标。外接电阻的双精度恢复帧保留供电电压并重算端口电流。
  读取本次运行产生的状态前会核对生产阶段、文件名和 SHA-256。校验失败报 E503。
  同一段多个 Save 别名、重复命名或忽略大小写后相撞的状态文件报 E407。
- 普通双精度电压扫描允许多个 `Goal`，每个接触只出现一次。首个有非零跨度的接触为主轴。
  所有目标使用相同的归一化进度 t，按 `V(t) = Vstart + t (Vgoal − Vstart)` 同步变化。
  其他电极保持原偏置。回退后按重试点重新计算所有目标。此路径不与电流控制、外接电阻、
  专用绑定控制或扩展精度组合。电流与电压目标可分段执行。
- 电压步长乘以本段 `|V1−V0|`；反向扫描保留 `step` 的负号。缺省采用手册 T-2022.03 Table 348：
  InitialStep=0.1、MinStep=0.001、MaxStep=1、Increment=2、Decrement=2。
  C4 `shrink_factor` 保留 Decrement 除数；runner deck `shrink_factor=1/Decrement`。
  省略的 InitialStep 限于给定的 MinStep 与 MaxStep 之间，省略的 MinStep 不超过实际 InitialStep。
  显式参数必须满足 `0 < MinStep ≤ InitialStep ≤ MaxStep ≤ 1`、`Increment ≥ 1` 和 `Decrement > 1`。
  全部目标电压跨度为零时变为单点平衡并记录 W211。
- Math 的 BreakCriteria 可各指定一个 Current 和 Voltage 接触，使用 AbsVal、MinVal 或 MaxVal。
  Voltage 限双精度，检查接受点的器件侧电压。达到任一条件时保留触发点并记录停止原因。
  例如下面的双目标扫描在阴极电压首次不高于 −9 mV 的接受点停止，随后保存该点。

  ```text
  Math { BreakCriteria { Voltage(Contact="cathode" MinVal=-.009) } }
  Solve {
    Coupled { Poisson Electron Hole }
    Quasistationary(InitialStep=.25 MaxStep=.25
      Goal { Name="anode" Voltage=.04 } Goal { Name="cathode" Voltage=-.02 }) {
      Coupled { Poisson Electron Hole }
      Plot(FilePrefix="cross" when(Contact="cathode" Voltage=-.009))
    }
    Save(FilePrefix="partial")
  }
  ```
- Plot/CurrentPlot 的 Time 范围展开后取排序去重并集；`vtk_bias_points` 保证电压必经点，C4 记录写出选择和全局 plot 序号。
- `Quasistationary` 电压扫描内的 `Plot(FilePrefix="…" when(Contact="…" Voltage=…) NoOverwrite)`
  使用被扫接触的器件侧电压。在第一个达到条件的接受点写出快照，不增加强制落点。
  串联电阻存在时，器件侧电压和外部供电电压分开记录。
  Current 目标要求先 `Set("<contact>" mode current)`，使用 `voltage_to_current`；达到后，
  WP5 必须将实测接触电压传给 `rebase_stage`。sidecar 的
  `sweep.voltage_to_current.max_inner_voltage_step_V` 可调整该段的求根电压步长基准。
  纯 WP4 发射器在没有实测初始电流时仍对显式 Time 中间点报 E407；WP5 用 `defer_current_times=True`
  先生成可校验计划，在运行 Current 段前用 `bind_current_start` 绑定前段 CSV 的实测电流与电压。
  `--check` 不求解，Current Time 映射会留待实际执行时绑定。
  若后续 Quasistationary 扫描另一接触的电压，且先前接触仍处于电流模式，
  Vela 可保持一个已设置的欧姆端电流。PLT 写出该端实际求得的内外电压，
  后续阶段以最后一个接受点的电压接续。
  未达 Goal 或 Current 后续接时，WP5 调用 `rebase_stage(..., update_saved_state=True)`，
  使前段 Save 对应的电压表也记录实测值；默认库调用继续保留原快照语义。
- 数值参数取 WP3 报告，按公开 v2 单位键写出；`band_to_band` 保留其 SI 约定，Auger 合成值由 SI 转 cm⁶/s。
  Scharfetter `taumax` 同时写入常数 SRH 的 `tau_n_s/tau_p_s`，避免回退到 C++ 内置寿命。
  材料参数声明不激活模型：普通 `SRH` 显式写 `srh_doping_dependence.enabled=false`，
  `SRH(DopingDependence)` 才启用掺杂寿命。普通欧姆接触固定两种载流子的准费米电势，
  前端显式关闭 Newton 的 minority-electron relaxation。
  缺省高场迁移率和雪崩驱动力按 SDevice DD 语义取准费米梯度；显式驱动力优先。
  雪崩采用 `generation=current_density` 与通用 SG edge `current_approximation=density_gradient`。
  此映射不启用 PN2D BV 模板专用的 SG/GSS-Laux 与 mixed-Voronoi 原子配置。
  不同材料要求互异的全局求解参数时报 E407。材料界面固定电荷展开为网格 region 对。
- 初始平衡保留 Gummel/Newton 初始化；已有状态的 Coupled 段用 warm-start Newton，
  `quasi_fermi_reference=contact_majority`，避免逐点 Gummel 破坏延续初值。
  同时启用现有局部连续性行检查（0.001）、行缩放和全局源/接触守恒检查（1%），
  单次准费米更新上限 0.1 V；不放宽已有验收门限，`min_newton_max_iter` 保持源 Iterations。
- metal_gate 使用第 2.5 节公式；Schottky 使用绝对功函数或 `barrier_eV`，采用 `thermionic_robin` 与 Newton。
  串联电阻仅允许配置在本段扫描接触；与电流目标互斥。
- sidecar 先按 C10 白名单校验，再递归合并对象、替换数组与标量；每个覆盖键记录 W207。
  不允许覆盖材料物理参数。`mixed_voronoi` 要求 C2 的非钝角资格、无钝角，
  最大角不超过 90°（仅容许 1e−8° 浮点误差），与当前运行时 non-obtuse 检查一致。
- sidecar 可显式选 `avalanche_current_support_profile=element_edge_sg_gss_laux` 或
  `legacy_cell_reconstructed`，应用完整的电流支撑、源映射、中点密度、节点体积和网格资格配置；
  拒绝拆分几何覆盖，必须已有 GradQF avalanche。它不激活模型或覆盖系数，记录 W207。
  前者依赖非钝角资格；后者完整恢复 barycentric/no-guard 配置。源导数按 Math 使用 local AD 或 frozen，
  接触元素保留原生 electric-field fallback。
  PN2D BV 参考案例随附显式 sidecar；验收报告记录其哈希，复用旧输出也核验它。
- sidecar 的 `high_field_gradient_discretization=edge_projection|transport_cell_vector` 只指定
  已激活 GradQF 高场迁移率的数值恢复方式；不激活模型或覆盖系数，按阶段应用并记录 W207。
  PN2D BV 显式选择后者，局部 AD 与诊断路径采用相同梯度。原子雪崩五项配置和 PN2D IV 不变。
- `solver.mobility.contact_electric_field_fallback: true` in the sidecar requires
  active GradQF high-field mobility. It uses the electrostatic field magnitude
  in transport cells touching a contact vertex and the carrier quasi-Fermi
  gradient in the interior. The BJTcurrentBC sidecar uses this setting to match
  the Sentaurus contact rule.
- C4 和公开 deck schema 均校验；额外遍历拒绝非有限值与 v1 键。错误使用 `DeckEmitError(message_id, **fields)`。

CTest `sdevice_deck_emit` 对七个 accepted 夹具比较完整 golden，并验证真实 runner 的平衡、电压扫描、电流目标与 HDF5 串接。
夹具测试补 `Parameter="models.par"` 后重新解析，不改变原始 IR golden。

### 2.8 编排器执行与输出（WP5）

`python -m vela_sdevice device ...`（源码运行时 `PYTHONPATH=scripts`）与原生入口使用同一 CLI。
`--check/-n` 完成 C1/C2/C3/C4/C10 gates 后写 manifest，不调用 runner；`-i` 仅执行首段平衡。
每个接受点回显一行，`-q` 关闭进度；线程数同时传入计划和四个 OMP/BLAS/Eigen 环境变量。
HDF5 子进程固定 `HDF5_USE_FILE_LOCKING=FALSE`。第一段失败、异常进程结束或 ExitOnFailure 返回 5；
runner 退出 2 映射为生成 deck 被拒的退出 4，并保留其输出详情。

工作目录通常为 `<stem>_vela`；非 ASCII 命令文件基名使用 `device_<sha256前8位>_vela`，保持 runner 暂存基名为 ASCII。

锁采用排他创建，记录 PID、主机、时间及所有权 token。存活进程、异地主机或无法读出所有权的锁返回 7；
只有同主机已死进程的锁自动回收，记录 W701。SIGINT/SIGTERM/Windows CTRL_BREAK 中止子进程、
保留最后接受点的 PLT/VTU/PVD，释放本进程锁，返回 8。

PLT 只发布完整且收敛的 CSV 行，通过临时文件替换增量更新；读取时使用稳定行快照。
VTU 在文件闭合后按 C4 全局编号及 FilePrefix 复制，PVD 原子更新，最终文件始终来自最后接受点。
`--plot-final-only` 只发布最终 VTU；成功后的 `--no-keep-intermediate` 移除工作目录阶段 CSV/VTU，
保留状态文件、输入、计划和诊断记录。失败与中止保留中间产物。FieldData 的 goal 状态针对该段；
整个流程的完成状态见 `run_manifest.json` 的退出码和各段记录。
普通双精度双端载流子变量扫描（`--two-terminal-population`）在同向续扫、物理模型与求解配置一致时，
保留交界点和前一个接受点。后段仍输出交界点，CSV 中 `accepted_endpoint` 表示复用，Newton 迭代为零。
Load 后沿已保存分支继续时，外推也使用该分支的前一点。反扫、提前停止后的重定位和补偿态不自动续接这对状态。
此机制用于保持分段前后的求解轨迹，不能据此判断极小电流的绝对精度。

`solve_resolution.json` 记录 Solve 命令行号、方程、实际方法、阶段依赖、目标及输出选择。
遇到 Load 时，`input_stage` 指向原 Save 的生产阶段。运行后用 `output_index.json` 对照每段的
`termination`、`terminal`、`checkpoint` 与输出文件。`curve.first_row` 为该段在对应电流文件内
从零计数的起始行，`accepted_indices` 仅列出实际写入的接受点序号。`fields` 记录场快照的
源文件、PointIndex、归一化进度和发布文件。稀疏输出时曲线和快照可选择不同的点。
如需复查原始 CSV 和 VTU，请保留中间文件。

`run_manifest.json` records the invocation arguments, physical constants
profile, and byte-level SHA-256 for the CMD and the input files read during
preparation under `input_files`. The existing top-level `sha256` remains the
normalized CMD hash used by stage output metadata.

`sd-sim --tdr-format=hdf5 device.cmd` writes one additional Sentaurus HDF5
TDR v16 next to the final VTU, using the same basename. Use
`--tdr-format=ogawa` to select Ogawa v17 with Zstandard compression. It exports the
final accepted field snapshot after the run, including materials, contacts
and available input interfaces. Nodal scalars and in-plane vectors use
Float64 display precision and carry TDR unit metadata. The existing PLT,
VTU, PVD and restart archives retain their roles. No Sentaurus installation
is required to write the file. This option requires a build with
`sentaurus_import` and HDF5 enabled. Ogawa also requires the Zstandard
development package when building the importer. A `--check` run writes no TDR.
The manifest records the TDR format, version, path, SHA-256, stage, accepted
point and electrode voltages under `tdr_output`. A failed writer reports E602 and leaves the
other published results available.

PN2D voltage-sweep CI uses repeatable `--field-snapshot STAGE:VOLTAGES` arguments to limit
stage VTU output. Each key is a zero-based executable stage index encoded
as a string, and each value lists existing voltage targets for that stage
in volts. An empty list suppresses stage VTU output. Required sweep points
and state checkpoints are retained, and current curves and acceptance
checks still cover the required bias range. SDS passes `--plot-final-only`
for packaged cases, so it publishes the VTU at the last accepted point.

runner 以 ASCII 暂存名读写输入与运行日志，编排器在段结束后将 runtime 日志合并至唯一用户日志，
以支持 Windows 中文和空格路径。用户日志含版本/提交/哈希、cmd 回显、映射决策、每段结果与结束摘要。
`.plt` 电流符号因子全局固定为 +1，多段 time 每段重置；WP10 的原生参考证据见第 3.3 节。

### 2.9 当前支持子集与验收层级

`--check` 通过表示输入、网格、材料和 stage/deck gates 通过。通用材料入口可用
`--default-par PAR` 指定经过核对的材料默认库，例如包含原生 PolySi 材料块的 PAR。
CMD 的 `File{Parameter}` 中的显式系数优先，材料报告记录默认库的文件和哈希。
对启用 `Mobility(Enormal)` 的输运材料，`EnormalDependence` 的电子和空穴系数分别传入
Enhanced Lombardi 求解模型。材料报告记录源值和单位转换。

对二维、300 K、PhuMob/Enormal/GradQuasiFermi 算例，`ElementVolumeAvalanche` 和
`RefDens_eGradQuasiFermi_EparallelToInterface_HFS`、`RefDens_hGradQuasiFermi_EparallelToInterface_HFS`
使用 PhuMob 单元输运和 Van Overstraeten SG 单元雪崩源。截断体积只用于雪崩源积分。
HFS 按载流子密度混合准费米梯度与半导体/绝缘体界面切向电场。保留接触电场选项的优先级。
binary64 电压扫支持耦合准费米入口和经典 Boltzmann 浓度入口。浓度入口可通过
sidecar 的 `solver.state_variables: "potential_density"`、
`solver.primary_variable_coordinates: "unit"` 及 `solver.coupled_operator: "legacy"` 选择。
浓度入口使用 `quasi_fermi_reference: "none"`、`quasi_fermi_update_limit_V: 0`
和 `continuity_row_scaling.enabled: false`。载流子逐行和全局连续性验收可继续启用。
Sentaurus 逐点对应性需单独验证。
扩展精度 PhuMob 单元算子也支持这两项计算。带 `ExtendedPrecision` 的通用 CMD
仍需扩展精度的材料与偏压数据、联动金属边界和 Newton 连续性验收。`--check` 输出的
`arithmetic.frontend_input_check` 列出每段所需的扩展精度输入和算子。
对这个组合启用 `Extrapolate` 时，预测初值未通过验收后会在同一个目标电压用上一个
已接受状态重试一次，再交给原步长控制。重试使用相同的 Newton 与守恒验收门槛。

带显式金属网格的二维电压扫描可用 `--ideal-metal metal.json` 选择等势近似。
配置的 `work_functions_eV` 按导体材料名指定绝对功函数，`corner_priority` 按区域名指定
功函数冲突处的优先级，越靠后优先级越高。每个连通金属区域必须连到单个端口，多个区域
可以共享一个端口。金属/半导体使用 Ohmic 条件，金属/介质使用与对应端口电压联动的
电势条件。`ideal_metal.json` 和运行清单记录投影结果。求解限于 binary64 电压扫描。

`sd-sim device.cmd --check --finite-metal metal.json` 验收二维原始导体网格。
`metal.json` 的 `materials` 以导入后的材料名为键，每项给出
`resistivity_273K_ohm_cm`、`temperature_coefficient_per_K`、
`temperature_coefficient2_per_K2`、`work_function_eV`，并在 `sources` 中逐项注明来源。
可以用十进制字符串保留材料卡的数值。输入验收保留原始顶点与金属三角形，
在 `finite_metal.json` 输出连通支路、焊盘、界面边及所属单元。多个支路可以连接同一焊盘端口。
直接运行时，STI 扩展精度路径保留导体网格，并将金属电势差与器件和串阻方程联合求解。
每个求解阶段的 `stageNN.csv.metal.jsonl` 逐接受点记录外压、焊盘电压、
焊盘总电流、金属最大压降和各支路的电流与守恒残差。
固定偏置可驱动直接连接半导体的端子。该端子的焊盘电流字段为空，
端子总电流由半导体通量给出。有限金属串阻需要对应的金属焊盘。
设置 `VELA_BORDERED_FAILURE_DUMP` 为诊断输出目录后，扩展精度线性验收失败时
会记录未缩放的 Jacobian、RHS、Newton 方向、缩放系数和逐行误差。
金属/介质转角处存在不同功函数时，用可选的 `corner_priority` 指定原始金属区域的优先级，
越靠后优先级越高。运行清单分别记录拓扑验收和已完成的求解阶段。

可通过 `--equilibrium-seed STATE.h5` 暖启动首个 binary64 `Coupled { Poisson Electron Hole }`
平衡阶段。实际求解时 runner 检查状态的网格及电势原点，并重新执行耦合求解。

| 输入 | 当前行为 | 限制/证据 |
| --- | --- | --- |
| File/Grid/Parameter | `.tdr` 或二维三角形 DF-ISE `.grd` + 同名 `.dat`；必须声明参数文件 | `sentaurus_import` 按文件头区分 HDF5 和 Ogawa TDR。Ogawa 需要编译时检测到 Zstandard。坐标 um，掺杂 cm^-3。DF-ISE 支持全局节点掺杂和按单个材料区声明 `validity` 的 TDX 节点掺杂，区域内按全局节点编号升序。 |

Ogawa 入口支持 TDR v17 的二维单几何、单状态、未加密 ODC-1 网格及受支持的
节点和接触场量。源坐标须为 μm，采用 X/Y 轴且无旋转或平移。Ogawa 文件及
每个解压后数组的上限均为 128 MiB。HDF5 和 Ogawa 使用同一套求解网格与
掺杂导出流程，可直接用 `File { Grid="mesh.tdr" }` 引用。
TDX 从 DF-ISE 生成的 TDR 可能会将掺杂单位标为 `?`。自动掺杂解析会拒绝
这类单位标签，需先按源数据确认并提供浓度单位。
| Electrode | 大小写敏感的接触名，Voltage、栅 Barrier/WorkFunction/Material、Schottky、Resist/Resistor | 不支持分布电阻或掺杂多晶硅栅；电阻只可在扫描接触；`sdevice_gate_contact_mapping`/`sdevice_deck_emit` |
| Physics | 等温 DD、Boltzmann/Fermi、常数/Masetti 迁移率、高场、SRH/Auger、OldSlotboom、VanOverstraeten、已映射带间隧穿与固定电荷 | 有效作用域需可表达；`.par` 活跃参数逐项门控；IALMob/热输运及未映射系数模型拒绝；`sdevice_materials` |
| Math | 线程、Iterations、Extrapolate、ExitOnFailure、AvalDerivatives、已映射 BreakCriteria；解析并记录 Digits/RelErrControl/ErrRef | stage Iterations 映射 max_iter；Extrapolate 映射到扫段的 `sweep.continuation.predictor.mode`，同段的 `Quasistationary(Extrapolate ...)` 或 `-Extrapolate` 优先；Digits/RelErrControl/ErrRef 按阶段映射，见下文 Math 参数与实际判停 |
| Solve | Poisson、初始/续接 Coupled、Quasistationary 同步电压目标或单电流目标、Save/Load、Plot/CurrentPlot Time、NewCurrentPrefix | HDF5 状态链，Current Time 在实际运行时绑定。拒绝同段混合电压与电流目标、多个电流目标及 Transient/Continuation/ACCoupled/System |
| ABA/外接电阻/电流目标/Schottky | 解析、校验、deck 发射已有覆盖；门控成功可生成计划 | `sdevice_deck_emit` + WP12 中性网格 `--check`；除具名验收外，原生数值资格未建立 |
| Plot | 第 3.3 节数据名、`/Vector`、VTU/PVD、ASCII 或 inline base64 binary | 不能提供的已识别字段 W202，顶层 CurrentPlot 空间测量见第 3.4 节 |
| sidecar | 数值/诊断白名单，数组/标量替换，对象递归合并 | 不允许改模型、电极、目标、材料或输出名；每个覆盖键 W207；第 2.7 节 |
| Workbench/Tcl/多器件 | 预处理指令、`@...@`、Tcl、Device/System 拒绝 | E101/E102/E103/E105；先用源工具生成预处理完成的单器件命令 |
| 等温 IV | 接受标准温度和表面热阻形式的 `Thermode` 并记录 W116。二维定压时，全局 `Physics{AreaFactor}` 将 PLT 端口电流从 A/µm 换成 A | 有源热输运仍需相应热方程支持。非单位面积因子暂不支持串联电阻、电流控制或电流停止条件 |

PN2D 的已绑定原生数值资格见第 3.3 节。Windows/Ubuntu 26.04 分发包的合成网格
与并发验证不替代原生 PN2D 在两个包中的数值验收；从解包入口运行的当前结果见
[当前原生包验收记录](validation/sdevice_delivery_revalidation_2026-10-22.md)：两平台 0V/IV/BV 与 check-only gates
均通过，运行后包指纹不变，范围保持第 3.3 节原契约。

### 2.10 可执行中性示例与 sidecar

[示例输入](../examples/sdevice/device_des.cmd)为 1 um 方形、4 节点/2 个直角三角形，
均匀施主 `1e15 cm^-3`、受主 0、300 K，扫描 anode 从 0 至 1 V，电流单位 A/um。
它演示接入与输出，不是具有原生参考的 PN2D 结基准。源目录只存输入；复制到忽略的构建目录运行。

Windows（在 worktree 根，已有 UCRT64 Release 构建）：

```powershell
$env:Path = "D:\msys64\ucrt64\bin;D:\msys64\usr\bin;$env:Path"
New-Item -ItemType Directory -Force build-release/wp12/example | Out-Null
Copy-Item examples/sdevice/* build-release/wp12/example/
Push-Location build-release/wp12/example
..\..\vela.exe device -P
Pop-Location
.\build-release\vela.exe device --check build-release/wp12/example/device_des.cmd
.\build-release\vela.exe device --threads 2 build-release/wp12/example/device_des.cmd
```

Ubuntu 26.04（在 worktree 根，已有 `build-linux26/`）：

```bash
mkdir -p build-linux26/wp12/example
cp examples/sdevice/* build-linux26/wp12/example/
(cd build-linux26/wp12/example && ../../vela device -P)
./build-linux26/vela device -h
./build-linux26/vela device -v
./build-linux26/vela device --check build-linux26/wp12/example/device_des.cmd
./build-linux26/vela device --threads 2 build-linux26/wp12/example/device_des.cmd
```

运行后查看 `run_des.log`、`current_des.plt`、`final_des.vtu`/`final_des.pvd` 与
`device_des_vela/run_manifest.json`；必须同时检查退出码及每段 `goal_reached`。
`-P` 写当前目录的 `models.par`，会覆盖同名文件，适合本例的新建运行目录。

`sd-sim` 根据 CMD 及引用的 PAR、网格和掺杂数据构建阶段。命令行需要显式选择算例的数值策略或诊断覆盖。

- `--numerics-profile bjt-m1-v1` 选用已验收的 BJT M1 数值策略。用 `sd-sim --help` 查看策略列表。
- `--field-snapshot 0:0 --field-snapshot 1:0.2,10` 选择既有的 VTU 保存点。空列表 `1:` 抑制该阶段的 VTU 快照。
- `--dg-coupling outer` 或 `--dg-coupling monolithic_box` 选择 DG 策略的耦合方式。
- 开发时可用 `--vela-config FILE` 应用受 schema 限制的临时覆盖。例如 `sd-sim device_des.cmd --vela-config device_des.vela.json` 只把 stage 1 的迭代上限提高到 60。

运行清单与阶段计划记录策略 ID、显式配置源哈希和规范化的有效覆盖哈希。哈希按键排序，并保留十进制字面量。
历史 Workbench 命令可用 `python scripts/migrate_sdevice_replay.py ARCHIVED_CONFIGURATION` 提取新版参数。将输出的 JSON 数组加入重放命令。归档配置文件可保留作审计材料。

```json
{
  "schema": "vela.sdevice_sidecar.v1",
  "description": "Set the iteration limit for the sweep stage only.",
  "apply_to": [1],
  "solver": {"max_iter": 60}
}
```

`apply_to` 省略或空数组表示所有 stage；序号来自 `stage_plan.json`。`solver` 可带数值控制，
但模型/温度键不在白名单；`sweep` 只允许 diagnostics。非法覆盖返回 E409/退出 4。
BV 原子配置需同时满足第 2.7 节条件，不能拿本例迭代次数 sidecar 当作 BV 资格配置。

日志优先级为 CLI `--verbose`（所有段 debug）→ 对应段 sidecar `runtime_log.profile`
→ default。编排器保留 profile 并固定 append 模式；`apply_to` 外的段不继承该覆盖。
WP12 发现的日志覆盖缺口已修复，并以真实 runner 日志核对 minimal/debug 与 CLI 优先级。

原生 SLOT BVDS 和 Id–Vg 的 `Enormal(IALMob)` 绑定使用 `--slot-reference-deck FILE --slot-dfise-grid GRD --slot-parameter-sha256 SHA256`。
需要多晶硅材料文件时，追加 `--slot-poly-parameters FILE SHA256`。
原生脚本若从外部 `Load` 开始，用 `--slot-load-state PREFIX H5` 绑定对应的 Vela 状态。相对绑定路径以 CMD 所在目录为基准。
该绑定使用参考配置中的材料、掺杂、离散及单元几何，并核对原生网格拓扑、
电极、IALMob/HFS 系数和 PAR 哈希。检查记录位于 `slot_ialmob_binding.json`。
在显式绑定的 SLOT BVDS 中，同时出现的 `AvalDensGradQF` 和
`ElementVolumeAvalanche` 由已核对的参考配置提供离散化，并记录在绑定报告中。
`IALMob(AutoOrientation)` 在显式绑定中按同名的 `100`、`110`、`111` 参数块
逐套核对并保留原始系数。显式 `AvalDensGradQF` 要求绑定 IALMob 密度梯度
雪崩源。绑定的 `ElementVolumeAvalanche` 要求独立的截断体积文件，单独保存原
输运单元体积。通用入口仍要求与对应网格、接触和求解配置完成绑定。
`--check` 可检查生成的各阶段；`ExtendedPrecision` 求解仍受完整精度能力检查。
`--check-arithmetic-input` 还会调用扩展构建的 C++ 输入审计。报告按来源列出
TDR 回环数据、实际绑定的网格和掺杂、阶段十进制控制及已接入的材料派生输入。
该入口止于输入审计。
STI 关断 BV 可通过专用 `sti_ialmob` sidecar 绑定。它核对 CMD 引用的 Grid
与 Parameter 的 SHA-256，读取 PAR 的三套 `AutoOrientation` 晶向参数，并绑定
投影网格对应的输运几何、裁剪雪崩面积和边耦合系数。输运几何声明
`"surface_rule": "sti_partial_layer"`。Si/SiO₂ 零距离三角形的低场法向按顶点的对边计算。
使用 `--ideal-metal` 指定金属功函数，配合 `--doping-mode reported` 读取本算例已核对的
TDR 施主与受主浓度。该入口使用 extended80、unit scaling 和电势加浓度未知量，
由同一个内压驱动漏极及其绝缘金属边界，串联电阻方程使用硅侧的漏极电流。
边耦合和雪崩面积文件必须与输入网格对应。

使用 `--finite-metal metal.json` 和 `--vela-config pp2574_des.vela.json` 运行原生金属关断 BV。
串阻使用焊盘反力电流。投影网格提供硅侧输运几何，金属支路保留独立电势差。
`AvalFlatElementExclusion=1.5` 在此入口记录为 W102，尚未执行平坦单元排除。
参见 [STI LDMOS 关断 BV 回归](../tests/regression/README.md#sti-ldmos-off-state-bv)。

### 掺杂来源判定

`sd-sim` 默认按区域判定掺杂来源。识别到独立施主或受主物种时，优先读取
该物种的活性浓度，再考虑化学浓度。没有物种时，由净掺杂和总掺杂重建；
只提供净掺杂时按符号拆分。在此流程中，通用汇总字段
`DonorConcentration` 和 `AcceptorConcentration` 不作为独立物种，除非
生效的字段定义明确将其登记为物种。

用 `--datexcodes FILE` 指定与参考 Sentaurus 运行一致的定义文件，允许多次
指定并按顺序叠加。CMD 同目录的 `datexcodes.txt` 最后叠加一次。未提供定义
文件时使用内置的常见硅掺杂物种定义，无法分类的浓度字段会指出对应区域。
`Math { ComputeDopingConcentration }` 可要求用识别到的物种重算净掺杂。
当前节点掺杂表由 (N_D,N_A) 表示。物种和保留的净掺杂或总掺杂冲突时，
预检报告冲突。明确希望沿用旧导入口径时可用 `--doping-mode reported`，
希望只读净掺杂时可用 `--doping-mode net-only`。显式口径应与参考运行绑定。

TDR 通过 `sentaurus_import` 的原始字段清单读取。GRD/DAT 使用
相同判定。`File{Doping}` 可指向同一个 TDR 或 GRD 及其配套 DAT。
独立掺杂网格会在预检中报出。逐区域方法、使用的字段和字典哈希写入
`mesh_qualification.json` 和运行清单。SLOT 的参考掺杂表必须与自动
判定结果逐节点一致，才能继续使用该绑定表及状态。

采用通用材料发射器时，`ExtendedPrecision` 材料卡的
`decimal_semiconductor` 保存 CMD 温度以及活跃 PAR 带隙和 Formula 1 DOS
参数。扩展精度构建在材料读卡时用这些值计算带隙、态密度和本征浓度，
再写入现有材料字段。DF-ISE 的掺杂文本也会保留到求解阶段读取的
`doping.csv`。TDR 仍按导入器的原始编码处理。SLOT 专用绑定继续读取
指定的材料与掺杂文件。绑定硅的温度、带隙、电子亲和势、两种态密度和
本征浓度与原生 PAR 的 binary64 投影一致时，宽精度阶段在材料卡中加入
硅的派生输入。其他材料继续使用已绑定值。

对已核对的原生 PolySi 默认参数，可通过 `poly_material_parameters` 指定
仅含所用材料 Bandgap 和两种 DOS 的参数投影文件及其 SHA256。材料读卡按
绑定卡的口径使用已折入 OldSlotboom 的带隙和温度修正后的亲和势。
启用前检查派生量与绑定材料在 4 个 binary64 ULP 内相符。参考势取自绑定材料。

电压阶段还会在 `decimal_stage_controls` 中保存接触电压、绝对扫描步长
和外电阻的十进制值。显式偏压点及由 `Time` 生成的输出检查点也保留
十进制值。阶段生成先用原始 CMD 数值计算电压跨度及对应检查点，复读或
重新绑定时使用实测电压的实际精度。DF-ISE 的原始坐标随网格传至读卡器。
当前运行时检查点、边界、网格和求解状态结构仍以 binary64 存储。

可单独检查解析器、schema、材料发射器和纯 deck 发射器（Windows）：

```powershell
$env:PYTHONPATH = (Resolve-Path scripts).Path
python -m vela_sdevice.cmd_parser build-release/wp12/example/device_des.cmd --output build-release/wp12/parser.json
python scripts/vela_sdevice/schema_validator.py schemas/vela.sentaurus_execution_ir.v2.schema.json build-release/wp12/parser.json
python scripts/vela_sdevice/schema_validator.py schemas/vela.sdevice_sidecar.v1.schema.json examples/sdevice/device_des.vela.json
python -m vela_sdevice.materials --par build-release/wp12/example/models.par --ir build-release/wp12/parser.json --materials Si --out build-release/wp12/materials
python -m vela_sdevice.deck_emit --ir build-release/wp12/parser.json --mesh-qualification build-release/wp12/example/device_des_vela/mesh_qualification.json --materials-report build-release/wp12/materials/materials_report.json --sidecar examples/sdevice/device_des.vela.json --out build-release/wp12/emitted
Remove-Item Env:PYTHONPATH
```

本节列出的命令在 WP12 中已实际执行；前面 `<...>` 与库接口 code block 是调用签名，需代入实际文件。

### 2. Math 参数与实际判停

成功生成阶段计划时，`sd-sim` 同时写入 `math_resolution.json`
（`vela.math_resolution.v1`），由 `run_manifest.json` 的 `math_resolution`
字段指向。可先运行 `sd-sim --check input.cmd` 检查映射，再运行仿真核实实际接受原因。

- `source` 保存 CMD 中 Math 关键字的原文和行号，`math` 为解析后的值，含默认值。
  直接传入 IR 时可能缺少源位置。默认 Iterations 为 50，Digits 为 5，RelErrControl 开启。
  Iterations 必须为正整数，Digits 为 0 到 15 的整数。
- `stages[].solve` 列出合并到该阶段的语句。末条语句的显式设置优先于 Math。
  `requested` 和 `origins` 记录迭代、阻尼和外推请求及来源。核对数值策略时请查看
  `solver`、`external_circuit`、`predictor`、`input_state`、`sidecar_overrides`
  和该阶段的 JSON 输入。它们反映应用器件配置和重设起点后的结果。报告只摘录已输出的字段，
  缺省行为由对应求解器决定。通用 Derivatives 没有统一开关，雪崩导数查看
  `derivatives.avalanche` 对应的 `source_jacobian`。
- `stopping.operands` 区分请求值、目标字段、实际配置值及覆盖情况。
  `matches` 仅表示配置值相符。判断是否用于收敛需要结合 `update_role`。
  适用的 `native_approx` 路径按物理更新误差 E < 1 或限定归一化范围内的映射 RHS < 1e-5 判停，
  另有有限性和线性精度检查。补偿载流子 Newton 按残差和相应质量条件判停，
  即使输入含 Digits 和 ErrRef，更新指标也不控制此路径的接受。
  单体四场密度梯度求解标为 `four_field_residual`，端到端扩展精度更新标为 `extended80_update`。
  独立 Poisson 阶段及冻结状态标为 `not_applicable`。W201 表示启发式映射。
  RHSMin 仅记录 W115，RHSMax 与 RhsAndUpdateConvergence 返回 E118。
  以上规则均未认定与原生 SDevice 严格等价。
- 实际运行后，若接受点 CSV 提供判停原因，清单中的 `stages[].newton_convergence_reasons`
  按原因计数。用 `--diagnostic newton-history` 可在受支持的双精度器件扫描中输出
  `stageNN_newton_attempts.csv` 与 `stageNN_newton_iterations.csv`，不支持扩展精度
  阶段或耦合负载线。E501、E502、E503 失败时，`fail_report.json` 可附带本次运行
  默认路径下最新尝试的 `newton_attempt`，按运行、分段和尝试编号关联末次迭代。
  自定义历史文件、没有新记录或该算法未提供的诊断量可能缺失。

## 3. 输出契约（C6）

### 3.1 文件命名

手册附录 C（Table 194）规则：基名含 `.` 的字符串按字面使用，否则追加 `_des.<ext>`
（命令 `_des.cmd`/`.cmd`，日志 `_des.log`，参数 `.par`，网格 `.tdr`，Save/Load `_des.sav`，
器件 Plot `_des.tdr`，电流 `_des.plt`）；Quasistationary 内的 plot/save 按全局序号编号
`<prefix>_NNNN_des.<ext>`；`Output` 缺省为 `output`；`NewCurrentPrefix` 前置到电流文件名。

**观测到的偏差（T-2022.03-SP2，按实测行为实现）**：`File{Output}` 不遵守“含 `.` 即字面”规则——
`Output="pn2d_0v.log"` 生成 `pn2d_0v.log_des.log`，`Output="singledevice.log"` 生成
`singledevice.log_des.log`，而 `Output="schottky_n_des.log"` 生成 `schottky_n_des.log`。
因此 Vela 的规则为：`Output` 值已以 `_des.log` 结尾则字面使用，否则追加 `_des.log`。
`Current`/`Plot`/`Grid`/`Parameter` 遵守手册规则（证据：`Current="pn2d_0v.plt"` → `pn2d_0v.plt`；
`Current="bjt_m0"` + `NewCurrentPrefix="bjt_m0_base_"` → `bjt_m0_base_bjt_m0_des.plt`；
`Current="schottky_n_iv"` + `NewCurrentPrefix="forward_"` → `forward_schottky_n_iv_des.plt`）。
证据目录见 [产物盘点](validation/sdevice_reference_artifact_inventory_2026-09-26.md)。

Vela 替换：器件 plot `.tdr` → `.vtu`；`.sav` → `.h5`；另生成 `<plot stem>.pvd` 序列索引
（timestep = 全局偏置点序号）。

### 3.2 目录布局

```text
<cmd 目录>/
  name_des.cmd
  <Output 解析名>                      # 单一 log，顺序追加
  <NewCurrentPrefix><Current 解析名>   # DF-ISE xyplot，每接受步追加（写 .tmp 再 rename）
  <Plot 解析名 .tdr→.vtu>             # 末态；失败/中止时为最后接受的状态，FieldData goal_reached=false
  <FilePrefix>_NNNN_des.vtu ...        # Solve 内 Plot(Time=...)；全局序号
  <Plot stem>_NNNN_des.vtu ...         # Configurable, one per accepted bias by default
  <Plot stem>.pvd
  name_des_vela/                       # 中间产物：execution_ir.json mesh.json doping.csv materials.json
                                       # mesh_qualification.json stage_plan.json simulation_stageNN.json
                                       # physics_resolution.json math_resolution.json solve_resolution.json
                                       # output_index.json
                                       # stageNN_state.h5 stageNN.csv run_manifest.json fail_report.json .lock
```

### 3.3 `.plt` 与 `.vtu`

- `.plt` 数据组：`time` + 每个电极的 `OuterVoltage`、`InnerVoltage`、`eCurrent`、`hCurrent`、
  `TotalCurrent`（Table 179）；2-D 电流单位 A/µm；`time` = 当前 Quasistationary 的 `t`；
  WP10 已用通过六项参考核对的 T-2022.03-SP2 v2 BJT m0 base/collector 文件确认：
  **每段重置为 0～1，不累加**（36/31 行；SHA-256 分别为
  `dd05b1888149055604614241312f51e8ba3da32028f5cf7b40d131d5aa391c26`、
  `0aff50fa989d04249b606e9b811a1fd655a7ea545ab4dcefe2e8293bfae0ed9b`）。
  电流符号全局固化为 `CURRENT_SIGN_FACTOR=+1.0`；依据同样通过核对的 v2 `pn2d_iv.plt`
  首三个正向 Anode 点及 Vela 原始 Anode 电流方向；PLT SHA-256
  `a5f712e3ba0bfeea221e0de681ce380b3ad4ab14eb42c63b1324eac431709b25`。
  符号核对采用已接受原始电流的 log-current 插值，只确定方向；数值幅值另行验收。
  当前结果见 [WP10 收口报告](validation/sdevice_wp10_closeout_2026-10-03.md)：原契约验收完成。
  后续[两平台部署包验收](validation/sdevice_native_package_e2e_2026-10-05.md)从解包入口产生全新候选，
  在相同契约下通过；它补齐交付证据，不扩大数值资格范围。
  IV 到达 10 V 并通过既定窗口。2026-10-06 BV 向量 GradQF 局部 AD 修复后完整扫线到 −20 V，
  曲线/KCL 与十个具名偏置场量锚点严格通过，契约要求十点全部满足，绑定同一网格、输入与新数值策略。
  −13.2 V 是原场量锚点，不是击穿电压；分段 log(I) 膝点拟合原生与 Vela 均 −19.405 V。
  旧 −20 V 空穴失败证据保留；不声明连续空间、其他网格或其他平台部署包的新资格。
  完整结果与指纹见[本轮记录](validation/sdevice_followup_2026-10-06.md)。
  附加诊断失败随 JSON 保留，不推导全反偏范围的空间资格。后续核对可复用已完成候选，
  cmd/par/grid/sidecar 必须通过指纹检查；配置漂移不能自动沿用 BV 场量资格。
- PN2D IV 的验收报告逐点记录阳极偏压 0–50 mV（含端点）的端子电流绝对不平衡量和相对比值。
  该区间及 CMD 非输出中间点仅作记录。区间外，CMD 的 Plot、CurrentPlot 指定偏压及扫压端点
  执行 2% 门限；验收核对这些输出偏压都有接受点。独立 PN2D 0V 算例执行零偏电流和守恒验收。
- `.vtu`：XML UnstructuredGrid，浮点数组为 Float64。默认使用 inline Base64 二进制数组
  和 UInt32 header，`--vtu-ascii` 可写出文本数组。二进制布局
  不是 appended raw。字段名/单位用当前 `src/io/VtuWriter.cpp::tdrFieldCatalogue()` 的 TDR 数据名
  （计划附录 B），向量为同名 3 分量数组；`region_id` CellData；`FieldData` 含 `VelaVersion`、
  `CmdSHA256`、`Stage`、`t`、`GoalReached`/`goal_reached`、`Unit:<array>`、
  扫描接触 `<name>_OuterVoltage_V`/`<name>_InnerVoltage_V`、各接触 `<name>_TotalCurrent_A_per_um`。
  所有电极的内/外电压及三种电流完整记录在 CSV/PLT；不要假定 VTU 含所有电极的内/外电压。
  只写 `Plot{}` 请求的字段，隐式追加 `ElectrostaticPotential`、`eDensity`、`hDensity`、
  `DopingConcentration`（`PlotExplicit` 时不追加）；无法提供的字段 W202 跳过。

### 3.4 电极角色和输出核对

SLOT Fermi/PhuMob 路径从四个启用电极的相邻材料识别唯一的多晶硅栅极和三个硅端。
未连接的 SiO2 或 Nitride 边界可以保留。没有雪崩模型时，要求先扫描硅端电压再扫描栅压。
原有模型组合及显式带隙收窄选择仍然有效。扩展精度栅极预偏置还检查导电区域隔离及其余端口零偏。
这些规则不改变 STI 或 PN2D 专用入口的资格要求。

常规等温漂移扩散 VTU 支持 `LatticeTemperature`（K，别名 `Temperature`）和
`IntrinsicDensity`（cm⁻³，带隙收窄前的材料值）。`EffectiveIntrinsicDensity` 仍输出有效本征浓度。
电子和空穴温度需要独立模型，不能用晶格温度代替。

检查和求解时，`run_manifest.json` 的 `input_warnings` 保留解析告警、行号和原始输入，即便
`--log-level error` 也可以核对。默认带 W102 的 `Method=ParDiSo` 不会切换线性求解器。
存在显式 Plot 请求时，实际求解后的 `final_plot_fields` 记录
末态 VTU 的数组名称、位置和分量匹配结果。状态有 `written`（匹配）、`unavailable`（无对应数组）、
`unknown`（未识别名称）和 `no_snapshot`（无快照）。该记录只核对末态文件，不代表数值精度或
所有中间帧。`--check` 不运行求解器，无法证明字段已写出。
#### 区域节点字段与精度支持

| 物理量 | 常规 DD | extended80 原生阶段 |
|---|---|---|
| 电势、载流子密度、掺杂、准费米势 | 节点值 | 节点值 |
| `LatticeTemperature` | 等温温度，K | 等温温度，K |
| `eLifetime`、`hLifetime` | SRH 有效区域，s，支持分区参数 | 按当前输运配置的 SRH 系数及掺杂操作数计算，s |
| `srhRecombination`、`AugerRecombination` | 分区复合时各侧使用自己的模型 | TrenchGate 传输阶段 |
| `TotalRecombination` | 分区复合时按区域计算 | 无通用输出 |
| `eMobility`、`hMobility` | 分区迁移率按同侧相邻单元计算 | STI IALMob、TrenchGate |
| `eAlphaAvalanche`、`hAlphaAvalanche` | 按分区电离定律计算 | 无通用输出 |
| `AvalancheGeneration` | 分区 SG 保留每个端点的电子、空穴源项份额 | STI IALMob、TrenchGate |
| `ElectricField/Vector` | 节点重构 | STI IALMob、TrenchGate |
| 电流密度矢量 | 支持 | TrenchGate |

同一寿命模型覆盖整个输运网格时沿用 VTU `PointData`。存在区域覆盖或绝缘区时，
对每个启用 SRH 的输运区域写入 `FieldData` 下的 `RegionPoint:<region_id>:<字段名>`。
每个数组按该区域三角形引用的全局节点编号升序排列并去重，单位键为 `Unit:<数组名>`。
同一界面节点可以在两个数组中分别取值。绝缘区和关闭 SRH 的区域省略寿命数组。
HDF5 与 Ogawa TDR 使用材料区域本身的节点次序。字段索引中的 `association=region_point` 表示分区数据。
迁移率、雪崩产生率和电离系数在 VTU 中保留全局节点投影供已有可视化工具读取。
同名分区数据存在时，CurrentPlot 与 TDR 只使用分区值，防止同一物理量重复发布。
扩展精度阶段保留原有物理模型资格检查。VTU 仅在发布时转换为 Float64。

分区雪崩输出限已支持的硅区 `density_gradient` 和 `genius_truncated` 组合。
先按各侧截断面积与碰撞电离系数分配边源项，保留原来的端点分配，再除以各侧节点控制面积。
显式关闭碰撞电离的区域产生率为零。体积和源项组装策略不变。

#### 顶层 CurrentPlot 空间测量

```text
CurrentPlot {
  ElectricField/Vector((0.01 0.025))
  AvalancheGeneration(Integrate(Semiconductor))
  ImpactIonization(Maximum(Semiconductor Coordinates))
  Potential(Average(Region="left"))
  eLifetime(Minimum(Material="Silicon"))
}
```

- 使用 Plot 字段别名和原始二维三角网格，坐标单位为 µm。点采样按三角形重心坐标插值，
  `/Vector` 返回三个分量。标量请求对向量场使用节点模长。区域运算只支持标量。
- 空域参数留空（如 `Average()`）表示全部单元。也可指定 `Semiconductor`、`Material="..."`
  或 `Region="..."`。找不到匹配区域时报 E407。`Maximum` 和 `Minimum` 遍历所选单元的节点，
  并列时选择编号最小的节点。`Coordinates` 额外记录 `node_id` 和 `point_um`。
- `Integrate` 和 `Average` 使用分片线性场，每个三角形给三个顶点各分配三分之一面积。
  普通场使用全局节点，分区场使用所属区域的节点值。积分基于输出场，不重算方程组装时的源项。
  分区极值同时记录 `region_id`，坐标相同的并列极值按区域编号选取。请求范围内有缺失侧时返回
  `field_unavailable`。界面采样遇到两侧不同的值时返回 `ambiguous_interface`。
  体浓度和体产生率按 1 µm 深度换算为每单位宽度的 `1/um` 和 `1/(s*um)`，
  其他场保留原单位乘 µm²，不乘端口电流的 `AreaFactor`。
- 正常求解按 Solve 中 `CurrentPlot(Time=...)` 实际选出的 PLT 行计算。每阶段结束后原子写入
  工作目录的 `current_plot.json`，保留原有 PLT 列。文件由 `run_manifest.json` 和
  `output_index.json` 引用。`stages[].first_row` 是该阶段在对应电流文件中的起始行号（从 0 开始），
  `samples[].values` 按顶层 `requests` 顺序排列。`accepted_index` 仅计接受步，
  `point_index` 对应原始 CSV 数据行及 VTU 的 PointIndex。`--check` 只解析及绑定请求。
- 默认补充测量所需的节点场。显式 `PlotExplicit`、sidecar 字段限制和 BVMethods 受限配置仍然生效。
  仅支持 ASCII 或 inline binary VTU。无法提供的结果分别标记为 `frame_unavailable`、
  `field_unavailable`、`component_unavailable`、`outside_mesh` 或 `nonfinite_field`，
  并通过 W202 汇总。未支持的请求继续报告 W105、W106 或 W118。TrenchGate NMOS BV 专用入口在最后的 `out` 扫描段
  逐行匹配 `out.csv` 和 `plot_NNNNNN.vtu` 的 PointIndex、归一化偏压，再发布空间测量和索引。
  此入口保留原有的输入指纹要求，预备阶段不发布空间测量，也不额外生成 PLT。

### 3.5 求解线程、阶段计时和显式字段

- `Math { NumberOfSolverThreads=2 }` 对读取 `VELA_LINEAR_THREADS` 的直接法后端传递线程请求。
  支持 1、2、4，其他正整数按 W102 记录，非正或非整数拒绝。也接受
  `Number_Of_Solver_Threads`。已设置的非空环境变量优先。若显式 `--threads` 小于
  CMD 请求，取不超过该上限的最大支持值。通用 `NumberOfThreads` 保持原有行为。
  `run_manifest.json` 中的 `solver_threads` 记录请求及来源，实际并行度须查看后端。
  TrenchGate NMOS BV 专用入口固定使用 SparseLU。
- `Math { WallClock }` 将每个执行阶段的耗时（秒）记入运行清单的
  `stages[].wall_time_s` 和阶段日志。包含等待求解进程和该阶段的在线输出处理。
  `-WallClock` 关闭计时报告。`--check` 不生成求解耗时。
- `Plot { eQuantumPotential }` 从启用了电子密度梯度模型的 DD 解读取有符号修正量（V）。
  经典阶段或缺少有效量子态时报告字段未写出，不从重启文件补值。
  `/Element` 请求未提供时按 W202 跳过，未知后缀按 W104 记录。
  若 `PlotExplicit` 在覆盖处理后没有任何可识别的字段，E407 阻止空列表被解释为导出所有字段。

#### 线性求解器选择与诊断

普通双精度流程按以下规则选择后端。未指定 `--linear-solver` 时保留原有行为，
先读取非空 `VELA_LINEAR_SOLVER`，否则由原生 runner 决定。解析器独立运行时仍会对
`Method` 和 `SubMethod` 给出 W102。

| 命令行选项 | 行为 |
| --- | --- |
| `--linear-solver sparselu`、`umfpack` 或 `pardiso_mkl` | 显式指定原生后端，优先于环境变量。脚本中被忽略的 Method 仍有告警。 |
| `--linear-solver cmd` | 仅接受一个全局 `Math { Method=Pardiso }`，值不区分大小写。将这一个请求绑定到 oneMKL PARDISO，保留其他告警。 |

显式 CMD 模式下，缺失、重复、Blocked、SubMethod、Solve 中的局部方法和不支持的
方法都以 E407 拒绝。所有显式后端选项均不适用于扩展精度或固定策略的 TrenchGate BV。
选择 PARDISO 只决定线性代数库，不保证与其他仿真器的非线性算法或参数一致。

```bash
sd-sim --check --linear-solver cmd device.cmd
sd-sim --linear-solver cmd device.cmd
```

检查模式只验证输入和策略，不能证明机器上已安装所选后端。运行时需要相应构建支持，
oneMKL 还需配置 `VELA_MKL_RT_LIBRARY`。显式选择不会在后端不可用时回退到默认值。
若成功返回的阶段未报告记录，或只观察到其他策略，显式选择会触发 E503。
无需线性求解的阶段仍可返回 `no_dispatch`。

`run_manifest.json` 的 `linear_solver` 记录来源、请求的后端和环境变量。
`Math { PrintLinearSolver }` 为每个执行阶段附上 `linear_solver_report`，
并在 info 或 debug 日志中输出策略及实际记录。使用 `-PrintLinearSolver` 关闭该输出，
基础计数仍保留。原生 extended80 阶段（含固定 TrenchGate BV 流程）在
`linear_solve_trace.completed.sparse_lu` 中按成功求解的右端项次数计数，
包括复用分解后的求解。分解本身、失败的求解和归档校验不计入该值。

#### 多器件后端切换回归

启用 `VELA_ENABLE_REFERENCE_U2022_CI` 并满足原有 U-2022.12 构建和运行条件后，
以下命令在同一组已校验输入上分别运行 SparseLU 和 oneMKL PARDISO。
检测到 SuiteSparse UMFPACK 时也会登记对应测试。

```bash
ctest --test-dir build -L '^solver-switch$' --no-tests=error --output-on-failure
```

每个后端都要通过 5 个 MOS 栅接触变体的平带电压检查，以及 Schottky I–V
曲线、分量和端口电流守恒检查。测试子进程继承一个无效的后端名称，实际选择
由 `--linear-solver` 指定。每个阶段都必须到达目标并有对应后端的成功求解记录。
结果按后端分别写入构建目录下的 `sdevice-solver-switch`，每份 `result.json`
保留 CMD 摘要及各阶段记录。不同后端的求解次数可以不同。

也可以用 `scripts/run_reference_u2022_ci.py` 的 `--solver-via-cli` 选项单独运行
同类检查。该选项要求每个阶段都有线性求解记录，不用于仅加载状态的阶段。

#### Math 关键字的运行证据

`run_manifest.json` 的 `math_keywords` 按 CMD 出现顺序记录下列八个 Math 选项。
`line`、`text` 保留位置和原文，`parsed` 记录解析值，`effective`、`origin`
在可解析出最终配置时记录绑定结果和来源，`evidence` 指向清单字段或工作目录文件。
重复设置保留先前记录并标记 `superseded`。整份脚本被拒绝时标为 `blocked`，
需结合脚本的错误和预处理诊断判断原因。仅通过解析或 `--check` 不能证明已执行求解。

| Math 选项 | 验证方式及边界 |
| --- | --- |
| `Method`、`SubMethod` | 默认保留请求和 W102，状态为 `ignored`。显式 CMD 模式下按上表验证。缺少方法名、纯数字或否定赋值会报错。 |
| `PrintLinearSolver` | 核对阶段报告和日志。检查模式不生成执行报告。 |
| `Transient=BE` | 当前稳态流程中标为 `not_applicable`，保留 W102。不能据此推断支持瞬态求解。 |
| `NumberOfThreads` | 对照阶段计划的线程配置和子进程环境。命令行覆盖时为 `overridden`。 |
| `NumberOfSolverThreads` | 对照 `solver_threads` 与后端记录。未支持的正整数标记 `unsupported` 并发出 W102。 |
| `WallClock` | 核对各求解阶段是否出现 `wall_time_s`。 |
| `PlotExplicit` | 核对实际发布的 VTU 节点场集合，配置值与最终输出分开保存。 |

常规直流扫描中，`stages[].linear_solve_trace.completed` 按调用线程上成功返回的
LinearSolver 求解策略计数。计数可以包含内部求解，不等于 Newton 迭代数。
`pardiso_thread_limits` 按 PARDISO 第 33 阶段使用的线程上限计数，不测量 CPU 并发度。
`matches_override`、`override_not_observed`、`multiple_policies` 描述与环境变量
`VELA_LINEAR_SOLVER` 或显式选项所选后端的对照，单靠名称差异不能认定自动回退。
未指定覆盖且有记录时标记 `observed`。空计数为 `no_dispatch`，没有报告为
`unreported`，两者均不证明某个后端生效。直接调用 runner 时可设置
`VELA_TRACE_LINEAR_SOLVES=1` 启用记录。

[原始 CMD 清单](sdevice_math_keywords.json) 来自 `tests/fixtures/sdevice`，包含被拒绝的输入。
以下 Linux 命令在仓库根目录运行，使用已经构建的测试目录。第一条用于有意更新清单。
如已配置 oneMKL 动态库并启用了 PARDISO，可在运行测试前另设
`export VELA_KEYWORD_TEST_MKL=1` 加入 1、2 线程对照。

```bash
python scripts/audit_sdevice_keywords.py --output docs/sdevice_math_keywords.json
ctest --test-dir build --show-only=json-v1 > build/inventory.json
VELA_KEYWORD_EVIDENCE="$PWD/build/pairs.json" ctest --test-dir build --no-tests=error \
  -R '^sdevice_keyword_(matrix|behavior)$' --output-on-failure
python scripts/audit_sdevice_keywords.py --inventory build/inventory.json \
  --proof build/pairs.json --output build/keyword-matrix.json
```

动态清单把 CTest 登记与实际运行分开。只有 `paired_runs` 附有 PN2D 零偏压展开后的
CMD、PLT 摘要、阶段和字段证据。`registered_only` 表示仅找到入口，不能计为回归通过。
相同 PLT 摘要用于检查忽略项是否影响本算例，不代表与 Sentaurus 数值等价。

### 3.6 核对物理模型与端口绑定

`sd-sim --check` 和正式仿真生成阶段计划时，`run_manifest.json` 的
`physics_resolution` 指向 `physics_resolution.json`。可按以下顺序检查模型来源。

1. `models` 保留有效 Physics 项的状态、参数和来源。满足 SLOT Fermi/PhuMob 条件并且
   未指定带隙收窄模型时，补入的 Bennett–Wilson 标为 `slot_phumob_default`。
   显式选择（包括禁用）优先，单独的 NoFermi 只控制统计修正。
2. `bindings` 记录材料及区域绑定，`parameters` 记录材料投影提供的 PAR 操作数及单位。
   预绑定的 SLOT 参考配置请同时核对 `slot_ialmob_binding.json`。
3. `stages` 列出各阶段的方程组、方法、扫描端、配置路径、实际写入的物理参数以及
   覆盖项。区域独立组装时，`regions` 包含各区域继承后的有效值与 PAR 来源。
   只在输入中出现某个系数不能证明对应方程已启用。`--check` 不执行求解，
   实际求解状态和迭代信息请查看运行清单及求解日志。

BJT 和 MOS 内置数值预设的端口平衡诊断按 CMD 电极绑定。外部 sidecar 中显式提供的
接触名称仍由用户指定。四端 MOS 仅根据材料邻接推断栅极，硅端的用途由脚本确定。

STI IALMob 使用已核验的五端配置。若 CMD 与 TDR 一起改名，在原有
`sti_ialmob` 对象中增加完整的 `terminal_roles` 映射，例如

```json
{"drain":"out","source":"low","gate":"ctl","substrate":"bulk","Psub":"pad"}
```

省略映射时沿用同名电极。每个角色只能绑定一个独立端口，投影后的栅极必须邻接
SiO2，另四端必须邻接 Si。漏端仍要求 1e12 Ω·µm 串阻及单一正电压目标。
改名后的 TDR 需重新核验几何和输入摘要，旧摘要会被拒绝。原有金属、材料、
精度和雪崩体积要求继续生效。

## 4. 消息目录（C8）

编号稳定、文案英文、每条带源文件行号（无行号时 `line=null`）。平台按编号匹配。
`{...}` 为替换位；`text` 字段保存原文 token。
解析器模板与 `cmd_parser/catalogue.py` 逐字一致；发射/运行期消息的 detail 随失败上下文变化，
例如附 runner stderr。以下登记覆盖当前代码中所有 E/W 编号；E201 是保留号，当前 argparse
缺命令文件实际发 E202/退出 2，尚不发 E201。各编号的首位数字仍定义退出码类别。

| 编号 | 级别 | 退出码 | 模板 | 触发 |
| --- | --- | --- | --- | --- |
| W102 | warning | — | `Math keyword '{kw}' is recorded and ignored (no Vela equivalent)` | `Transient=BE`、`Method`、`SubMethod`、不支持的求解线程数及诊断选项 |
| W103 | warning | — | `Coupled option '{kw}' is recorded and ignored` | `Method`、`SubMethod`、`CNormPrint` |
| W104 | warning | — | `Plot field '{name}' is not a known data name or alias; skipped` | `Plot{}` 未识别名字 |
| W105 | warning | — | `CurrentPlot coordinate sample '{text}' is ignored` | 不支持的坐标表达式，例如三维坐标 |
| W106 | warning | — | `CurrentPlot integral or extremum '{text}' is ignored` | 不支持的区域或统计表达式 |
| W107 | warning | — | `File keyword '{kw}' is recorded and ignored (extra output only)` | `NewtonPlot=`、`ACExtract=`、`Extraction=`、`NonLocalPlot=` 等纯附加输出 |
| W108 | warning | — | `Plot option '{kw}' is ignored` | `-Loadable`、`DatasetsFromGrid`、`-PlotLoadable` 等 |
| W109 | warning | — | `Keyword '{kw}' appears more than once; the last occurrence is used` | 同段重复关键字 |
| W110 | warning | — | `Quasistationary step parameter '{kw}' is absent; sdevice default assumed` | 缺 `InitialStep/MinStep/MaxStep/Increment/Decrement` |
| W111 | warning | — | `Extrapolate option '{kw}' is ignored` | `Extrapolate(Order=...)` |
| W112 | warning | — | `Electrode attribute 'Resistor' accepted as an alias of 'Resist' (Table 206)` | `Resistor=` |
| W113 | warning | — | `Electrode attribute '{kw}={value}' equals the default and is dropped` | `Poisson=Dirichlet`、`AreaFactor=1` |
| W114 | warning | — | `Physics model '{key}' is recorded as metadata only` | 有效集中 `status=metadata_only` 的模型 |
| W115 | warning | — | `Math RhsMin is recorded but the native RHS stopping test is not mapped` | Vela 的残差范数及接受规则仍按当前求解路径执行 |
| W116 | warning | — | `Thermode boundaries are inactive for an isothermal calculation` | 等温求解不装配热边界 |
| W117 | warning | — | `Electrode attribute '{text}' is only applied to Schottky contacts and is ignored here` | 非肖特基接触的电子、空穴复合速度 |
| W118 | warning | — | `Top-level CurrentPlot request '{text}' is ignored` | 顶层其他请求，保留 Solve 内的时间采样 |
| W201 | warning | — | `Math '{kw}={value}' mapped heuristically to '{vela}'` | Iterations 映射 `solver.max_iter`；Digits/RelErrControl/ErrRef 依求解路径生效，参见 `math_resolution.json` |
| W202 | warning | — | `Plot field '{data_name}' is not available in Vela; skipped` | 如 `eTemperature` |
| W203 | warning | — | `Implicit plot fields appended: {list}` | 无 `PlotExplicit` 时 |
| W204 | warning | — | `Device plot '{tdr}' is written as '{vtu}'` | `.tdr`→`.vtu` |
| W205 | warning | — | `State file '{sav}' is written as '{h5}'` | `.sav`→`.h5` |
| W206 | warning | — | `Stage {n} stopped at {contact}={V} V before reaching its goal {goal} V; continuing from the last accepted bias` | 未达 Goal 且无 `ExitOnFailure` |
| W207 | warning | — | `Sidecar override applied to stage {n}: {key} = {value}` | `<stem>.vela.json` |
| W208 | warning | — | `Load restores electrode voltages to {table}` | `Load(FilePrefix=)` |
| W209 | warning | — | `Schottky contact '{name}': default recombination velocities {e}/{h} cm/s injected` | 缺 `e/hRecVelocity` |
| W211 | warning | — | `Stage {n} has zero voltage span; emitted as a single equilibrium point` | WP4 退化扫描 |
| W210 | warning | — | `Thread count {n} taken from Math{NumberOfThreads}` | 无 `--threads` |
| W701 | warning | — | `Stale lock from PID {pid} on {host} replaced` | 锁文件进程不存在 |
| E101 | fatal | 1 | `Workbench preprocessor directive '{text}' is not supported; preprocess the deck first` | `#if #elif #else #endif #setdep #define #include #noprint #header #endheader #split #endsplit #exit` |
| E102 | fatal | 1 | `Workbench placeholder '{text}' is not expanded` | `@…@` |
| E103 | fatal | 1 | `Tcl block '!( ... )!' is not supported` | `!(` … `)!` |
| E104 | fatal | 1 | `Syntax error: {detail}` | 括号不匹配、未知段名、非法赋值 |
| E105 | fatal | 1 | `Section '{name}' is not supported` | `System{}`、`Device{}`、`Optics{}`、`Transient`（段级） |
| E106 | fatal | 1 | `Physics model '{key}' is not supported` | `IALMob` 需要有效的几何绑定。`hQuantumPotential`、`Okuto` 不在当前 STI BV 入口内。`Thermodynamic`、`Hydrodynamic`、`eTemperature`、`Lackner` 和 `UniBo` 仍会触发此错误。 |
| E107 | fatal | 1 | `Physics token '{text}' is not recognised` | 未知模型名/占位符 |
| E108 | fatal | 1 | `Electrode attribute '{kw}' is not supported` | Table 206 中未映射属性（`Charge= Current= DistResist EqOhmic Neumann AreaFactor≠1 Material=…(N=|P=)`） |
| E109 | fatal | 1 | `Solve statement '{text}' is not supported` | `System(...)`、`Transient`、`ACCoupled`、`Plugin`、`Continuation`、`Unset`、`Set` 非 `mode current` |
| E110 | fatal | 1 | `Goal form '{text}' is not supported` | 重复接触、混合目标、多个电流目标、`Regexp`、`Model=/Parameter=`、`DopingWell` |
| E111 | fatal | 1 | `Electrode attribute '{kw}' is not defined in Table 206` | 未知属性 |
| E112 | fatal | 1 | `File keyword '{kw}' changes inputs or physics and is not supported` | `Load= Save= MobilityDoping= LifeTime= OpticalGenerationInput=` 等 |
| E113 | fatal | 1 | `Effective Physics model sets differ between semiconductor regions: {detail}` | 作用域展开后不一致 |
| E114 | fatal | 1 | `Grid file '{name}' has an unsupported extension (expected .tdr or .grd)` | |
| E115 | fatal | 1 | `Command file cannot be decoded as UTF-8/ASCII text or is empty` | |
| E116 | fatal | 1 | `Coupled equation '{name}' is not supported` | `Contact Circuit Temperature eTemperature hTemperature`，以及 `hQuantumPotential` |
| E117 | fatal | 1 | `Electrode Name=Regexp(...) is not supported` | |
| E118 | fatal | 1 | `Math keyword '{kw}' is unknown or unsupported` | 如 `Cylindrical`、`AvalFlatElementExclusion`、`RhsAndUpdateConvergence` |
| E119 | fatal | 1 | `Coupled option '{kw}' is unsupported` | 如 `CheckRhsAfterUpdate` |
| E120 | fatal | 1 | `NotDamped={value} activates unsupported Bank-Rose damping before Iterations={iterations}` | 联立阶段要求当前求解路径尚未支持的 Bank–Rose 设置 |
| E201 | fatal | 2 | `No command file given (reading from stdin is not supported)` | 保留号；当前缺命令文件走 E202 |
| E202 | fatal | 2 | `Option '{opt}' is not supported by vela device` | |
| E301 | fatal | 3 | `File{Parameter} is not declared: vela device requires a parameter file (add Parameter="<name>.par" or export the defaults with 'vela device -P')` | 缺 `Parameter`/`Parameters` |
| E302 | fatal | 3 | `Grid file '{name}' not found` | |
| E303 | fatal | 3 | `Parameter file '{name}' not found` | |
| E304 | fatal | 3 | `DF-ISE companion file '{name}.dat' not found` | |
| E305 | fatal | 3 | `Command file '{name}' not found` | |
| E401 | fatal | 4 | `Electrode '{name}' has no matching contact in the mesh (contacts: {list})` | |
| E402 | fatal | 4 | `Mesh is not a 2-D triangle mesh ({detail})` | |
| E403 | fatal | 4 | `Material '{name}' is neither built in nor defined in the parameter file` | |
| E404 | fatal | 4 | `Parameter '{path}' of active model '{model}' cannot be imported ({status})` | `approximated` 无 `--allow-lossy`、`unsupported_*` |
| E405 | fatal | 4 | `Mesh coordinates are implausible (bounding box {box} um)` | |
| E406 | fatal | 4 | `Generated deck '{deck}' fails schema validation: {detail}` | |
| E407 | fatal | 4 | `Stage chain is inconsistent: {detail}` | 状态文件依赖、`t` 越界、起始电压不一致、补偿版 PN2D 雪崩使用未经验证的钝角网格 |
| E408 | fatal | 4 | `Node-volume policy '{policy}' requires a non-obtuse mesh ({n} obtuse elements)` | |
| E409 | fatal | 4 | `Sidecar '{file}' is invalid: {detail}` | 白名单外键、schema 失败、合并后 deck 失败 |
| E410 | fatal | 4 | `Parameter file '{name}' cannot be parsed: {detail}` | `.par` 语法无法分类（`ParParseError`） |
| E501 | fatal | 5 | `Equilibrium stage failed: {detail}` | 首个 stage 不收敛 |
| E502 | fatal | 5 | `Stage {n} failed with ExitOnFailure: {detail}` | |
| E503 | fatal | 5 | `Solver terminated abnormally (exit code {code})` | runner 崩溃 |
| E601 | fatal | 6 | `Cannot write output file '{name}': {os_error}` | |
| E602 | fatal | 6 | `Output writer failed for '{name}': {detail}` | |
| E701 | fatal | 7 | `Another vela device run holds '{lock}' (PID {pid} on {host})` | |
| E801 | fatal | 8 | `Interrupted by signal {sig} at stage {n}, {contact}={V} V; partial outputs kept` | |

## 5. 执行 IR v2 约定（C1 补充）

schema 之外、golden 夹具所依赖的确定性规则：

1. **注释与预处理扫描**：先在原文上扫描 `#<directive>`（仅第 4 节 E101 列出的指令名，
   `#Thermal`/`#Plot(` 等视为注释）、`@…@`、`!( … )!`；再剥离 `*`/`#` 到行尾的注释（`*`/`#`
   必须是 token 起始；引号内文本不受影响）。
2. **哈希**：`source.sha256` = 去 UTF-8 BOM、CRLF→LF 后的文本 SHA-256；BOM/CRLF 变体产生相同 IR。
3. **文件名**：按第 3.1 节；`files.current.raw` 为 null 时 `resolved` = `<cmd stem>_des.plt`
   （stem 去掉 `_des.cmd`/`.cmd`）；`files.plot.vela` = `resolved` 的 `.tdr`→`.vtu`。
4. **电极属性**：只记录 deck 写出的属性；`Resistor=` 折叠为 `resist_ohm_um` 并发 W112；
   `Poisson=Dirichlet`/`AreaFactor=1` 丢弃并发 W113；其它 Table 206 属性 → E108，未知 → E111。
5. **Physics 规范键**（`effective[].key`，按 ASCII 升序排列）：
   `EffectiveIntrinsicDensity.OldSlotboom`、`EffectiveIntrinsicDensity.NoFermi`、`Fermi`、`Mobility.DopingDependence`（别名 `DopingDep`）、
   `Mobility.HighFieldSaturation`（别名 `HighFieldsaturation`；`e/hHighFieldSaturation` 保留前缀为
   `Mobility.eHighFieldSaturation`/`Mobility.hHighFieldSaturation`）、`Mobility.Enormal`、
   `Recombination.SRH`（`parameters.doping_dependence`/`temperature_dependence`）、`Recombination.Auger`、
   `Recombination.Avalanche`（`parameters.model`、`parameters.driving_force`，均只在写出时存在）、
   `Recombination.Band2Band`（`parameters.model`）、`eQuantumPotential`。`Temperature=` 不进入
   `global[]`，写入 `temperature_K`（缺省 300）。`vela` 字段为说明性映射字符串，WP4 可修正其内容
   并同步更新 golden。`Fermi + OldSlotboom` 默认发射
   `solver.bandgap_narrowing.fermi_statistics_correction=true`；显式
   `EffectiveIntrinsicDensity(NoFermi)` 将其设为 `false`，仍保留 Fermi 载流子统计。
   未显式声明 Fermi/NoFermi 时省略修正键，保持 C++ 默认 `false`。该开关独立于材料 `ni` 中已折入的 `dEg0`；
   采用旧前端映射的 Fermi + OldSlotboom 数值结果须重新基线化，不能继承旧资格。
6. **Plot 别名 → 数据名**：`Potential→ElectrostaticPotential`、`eQuasiFermi→eQuasiFermiPotential`、
   `Doping→DopingConcentration`、`eCurrent→eCurrentDensity`（`TotalCurrent→TotalCurrentDensity`）、
   `SRH/SRHRecombination→srhRecombination`、`Auger→AugerRecombination`、`Band2Band→Band2BandGeneration`、
   `ConductionBand→ConductionBandEnergy`、`ValenceBand→ValenceBandEnergy`、`Affinity→ElectronAffinity`、
   `BandGapNarrowing→BandgapNarrowing`、`eENormal→eEnormal`；其余与附录 F 同名。`/Vector`、`/Element`
   后缀决定 `component`，`name` 不含后缀。
7. **Math 默认值**：`iterations=50`、`digits=5`、`rel_err_control=true`、`extrapolate=false`、
   `derivatives=true`、`aval_derivatives=true`、`compute_ionization_integrals=false`、
   `break_at_ion_integral=null`、`exit_on_failure=false`、`number_of_threads=1`；`ErrRef` 缺省 null。
   省略 `ExtendedPrecision` 或写 `-ExtendedPrecision` 时使用 `double`。
   `ExtendedPrecision` 和 `ExtendedPrecision(80)` 均映射到
   `solver.arithmetic_precision="extended80"`，默认要求
   `solver.require_end_to_end_precision=true`。运行前，`sd-sim` 核对求解器的
   实际浮点格式、求解链覆盖和后端能力，并写入 `run_manifest.json`。
   当前混合精度构建会拒绝此端到端请求。其他位数和互相矛盾的开关会在解析时被拒绝。
   纯硅双欧姆接触的电压扫描可显式选择
   `--two-terminal-population --compensated-population --allow-mixed-extended80`。
   该组合沿用混合精度线性求解和状态接口，仍有 binary64 环节。
   运行时能力检查通过后标记为 `two_terminal_mixed_reference`，各阶段
   `require_end_to_end` 为 false。该选项与 `--check-arithmetic-input` 互斥。
   对[分区硅模型](config_schema.md#independent-silicon-regions)，在 CMD 中设置
   `Math { ExtendedPrecision(80) }`，运行 `sd-sim device.cmd --allow-mixed-extended80`。
   必须有实际生效的区域模型或 PAR 区域覆盖。此时沿用准费米势 Newton 求解，
   无需添加双端口浓度求解选项。执行时在 `run_manifest.json` 中核查
   `arithmetic.capability_check` 为 `regional_qf_mixed`。
   混合精度分区求解在每个阶段结束后核对实际精度，再发布该阶段的结果。
   若成功阶段未报告 `extended80`，返回 `E202` 并停止后续阶段。
   分区 SRH 寿命、SRH 和 Auger 速率与偏导数公式、节点源项与 Jacobian 的分区加权求和
   使用扩展算术。输入参数、载流子状态、过剩载流子乘积、各侧返回值、迁移率、
   雪崩、全局线性系统和 VTU 仍有双精度边界。可用字段与常规 DD 相同。
   省略显式混合选项时，分区模型不接受端到端扩展精度请求。
   旧入口 `--pn2d-population` 继续保留原有接触名和混合精度规则。
   `--check` 可以检查生成的各阶段配置，求解器能力标为 `not_evaluated`。
   对启用 `ExtendedPrecision` 的 DF-ISE GRD/DAT 输入，还可通过
   `sd-sim device.cmd --check-arithmetic-input` 核对原始数值在 C++ 扩展标量中的表示。
   该检查在工作目录写入输入哈希、字面量、十六进制浮点值，以及热电压和单位换算结果。
   它在初始求解前结束。
   TDR 输入通过 `sentaurus_import` 导出坐标和掺杂。输入检查按
   binary64 的往返规则恢复导出值，然后精确升为 80 位，并记录原 TDR 与
   导出文件的身份。
   原生 SLOT 可用下列命令核对经过验证的 Vela 配置。指定的 DF-ISE 网格
   应来自同一器件。检查输出包含低场、高场系数映射和几何身份。
   `sd-sim device.cmd --check-slot-ialmob reference.json --slot-dfise-grid mesh.grd`
   记录并忽略的关键字进入 `math.ignored`（关键字按原拼写）并各发一条 W102。
8. **Solve 语句与 stage**：`Poisson` 裸语句 → `statements[].kind="poisson"`，stage 视同
   `Coupled{Poisson}`；`Coupled` 无 `Iterations` → `iterations=null`；顶层 `Plot(FilePrefix=)`
   折叠到最近一次求解或 Load 的 `outputs.plot_files`（`time=null`，文件名 `<prefix>_des.tdr`）；
   Quasistationary 内 `Plot(... Time=...)` 文件名 `<prefix>_NNNN_des.tdr`；`NewCurrentPrefix` 更新
   后续 stage 的 `current_prefix`；`Set("c" mode current)` 记入后续 stage 的 `current_mode_contacts`。
   Load 恢复对应 Save 记录的电流控制模式。每个 Quasistationary 需要一个 Poisson 或 Coupled，
   最多一个 CurrentPlot 时间表。Set、Save、Load 和 NewCurrentPrefix 放在各段之间。
   首个目标保存在 `goal` 中，后续同步电压目标按脚本顺序保存在 `additional_goals` 中。
   可选键只在有内容时出现。
9. **analysis.kind 规则**：R1 无 Quasistationary → `equilibrium`；R2 单个电压扫描且存在
   `Recombination.Avalanche`、`ComputeIonizationIntegrals`/`BreakAtIonIntegral` 或电流
   或电压 `BreakCriteria` → `bv`；R3 单个电压扫描（其它） → `iv`（单个电流目标扫描也记 `iv`，
   `reason` 为 `"R3: one Quasistationary with a current goal"`）；R4 多个 Quasistationary → `multi_stage`；
   R5 在门 1 被拒（预处理指令/占位符/Tcl 块）或文件不可解码（E115）→ `rejected`，各节不再求值，
   `electrodes`/`solve.statements` 为空；其它致命发现仍按 R1–R4 推导（`verdict` 单独表达拒绝）。
   `reason` 字符串固定为 `"R<n>: <本节描述>"`（见 golden 与 `scripts/vela_sdevice/cmd_parser/solve.py`）。
10. **verdict**：`accepted` = `errors` 与 `preprocessor_findings` 皆空；`exit_code` 取致命发现中
    最小的退出码段（E1xx→1，E301→3）；`fatal_ids` 按首次出现顺序去重。

## 6. 夹具与比较规则

`tests/fixtures/sdevice/fixtures.json` 列出每个 deck 的来源、LF 归一化哈希、golden 与比较模式：

- `compare="full"`：解析器输出与 `*.ir.json` 作为解析后的 JSON 相等（键序无关）。
- `compare="findings"`：只比较 `verdict`（完全相等）以及 golden 中出现的
  `preprocessor_findings`/`errors` 列表（逐项 `{id,line,text}` 相等，顺序一致）。

主验收 deck（pn2d、schottky、genius_bjt）原文都没有 `Parameter=`，golden 因而带 `E301`；
验收运行使用追加了 `Parameter="models.par"` 的副本（该文件即 `sdevice -P` 的默认参数导出），
该处理已确认，WP10 的 PN2D/BJT 原生 v2 最小重跑也显式声明 Parameter；原始夹具与其 golden 保留历史缺失信息。

## 7. 决策收口与独立后续

当前完成状态见 [WP12 DoD 账本](validation/sdevice_wp12_closeout_2026-10-05.md)与
[补缺任务表](validation/sdevice_native_package_e2e_2026-10-05.md)，详细工作包见
[开发计划](superpowers/plans/2026-09-26-sdevice-cmd-direct-run-development-plan.md)。
[2026-09-30 交接文档](validation/sdevice_cmd_frontend_handoff_2026-09-30.md)保留当日快照，不是当前任务队列。

- A-1 VM 归档布局、A-2 `Parameter` 缺失处理、A-3 重跑时机、A-4 多段 `.plt` 的 `time` 语义：
  旧盘点见 [产物盘点](validation/sdevice_reference_artifact_inventory_2026-09-26.md) 第 6 节；
  用户已授权并完成 PN2D 0V/IV/BV 和 BJT m0 的最小 v2 重跑。WP10 已固化 A-4 与 C6，
  历史具名验收见 [WP10 收口报告](validation/sdevice_wp10_closeout_2026-10-03.md)。
  2026-10-06 用户已授权剩余 WP14；栅五组原生控制与 C7 完成，BVmethods 各分支已执行，
  D 精度修复成功；外接电阻 v4 的瞬态获取、独立稳态及阈值以下的静态续扫通过，
  原模型/电阻/停止值不变，C7 六项通过，当前 manifest 更新为 v4，v1/v2/v3 保留。
  原始从零 QS 轨迹仍失败；原生 Transient 获取不扩展前端语法，见[本轮记录](validation/sdevice_followup_2026-10-06.md)。
  后续[纯 QS 诊断](validation/bvmethods_zero_qs_diagnosis_2026-10-06.md)确认同一 13 kV 负载下存在两个不同稳态解；
  放大外步长及电流控制对照仍未完成原路径；已授权的辅助栅候选及同路径大栅步长对照均失败，
  最高栅压约 0.096695 V，未到 0.2 V，已单独归档并核验。
- A-5 C++ `MaterialDatabase` 内置 Si/SiO2 与本文第 2.4 节默认库的对齐及重新基线化：
  见 [WP13 材料对齐记录](validation/builtin_material_alignment_2026-10-05.md)。
- C5 新增键已由 WP6 回填第 2.6 节；C6 的 `time` 语义与符号因子由 WP10 回填第 3.3 节（C3 见第 2.4 节）。


### Explicit physical constants compatibility

The frontend/fresh-build default is Sentaurus U-2022.12; explicit CODATA2018 preserves historical reproduction. Use
`vela device <deck.cmd> --physical-constants-profile sentaurus_u2022_12`
with the corresponding CMake build to regenerate material densities. A different
solver profile rejects those materials. See
[physical constants profiles](config_schema.md#physical-constants-profiles)
for values, metadata and the untagged-material policy.

### BVMethods population defaults

The explicit BVMethods operator profile emits potential/density primaries,
Unit Newton coordinates, local 1% nonpositive-population protection and a
1e-100 cm^-3 floor. Each target starts with Full derivatives. A protected
accepted write triggers mobility/AV derivative omission on the next
linearization; the physical RHS and SRH derivatives remain live.

`population_stopping_rule: native_approx` uses physical update error E<1 OR
the diagnostic mapped RHS norm<1e-5. The map remains limited to the frozen
reference normalization; outside that domain only valid E can stop. This
does not claim native RHSMin equivalence. Independent work-point quality
is reported; nonfinite and linear precision rejection remain enforced.

The effective Coupled stage's Iterations overrides Math for the external
resistor budget and adaptive increment. Digits and explicit Poisson and carrier ErrRef values populate
its update metric, with explicit sidecar controls taking precedence.
Absolute update control is unsupported by native_approx and fails conversion.
RhsMin is recorded with W115. RhsAndUpdateConvergence and RHSMax return E118. Explicit physical coordinates/legacy stopping/full
derivatives or QF state preserve rollback paths. Other operator defaults and
the PN2D discretization bundle remain separate.

The maintainer snapshot generator `generate_default_models_par.py` retains
its historical CODATA snapshot default; pass its explicit compatibility
profile to generate the separately named compatible snapshot. User-facing
material emission defaults to compatibility and never retags old scalars.

An explicit sidecar sweep.vtk_fields may project unsupported BV Plot diagnostics
to the five schema-listed basic-state fields. The nonempty, unique selection
is recorded with W207; it does not qualify omitted current/source exports.
