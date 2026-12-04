# SDS Desktop Workbench

SDS (Semiconductor Device Simulator) runs a library of read-only cases
through `sd-sim.exe`. See the [English quick-start GIF](media/sds-getting-started-en.gif)
recorded on the T470p.

## Quick start

1. Extract the full Windows ZIP and open `SDS.exe`. Use the language icon
   in the toolbar to switch between English and Chinese.
2. Set **Device type** to **PN2D**, select **PN2D Zero Bias**, and click the
   blue **Run Current** button.
3. When the status reads **Target reached**, view the zero-bias operating
   point in **Curve**. Use **Mesh**, **Final Field**, and **Log** to inspect
   the geometry, physical quantities, and solver output.
4. To reopen a result, select its case, choose **Open Saved Run** from the
   **File** menu, and select the run directory. Use **Open Run Folder** in
   the same menu to locate the input and output files for the run.

## Packaged cases and CTest

| Device type | Inputs in the Windows package | Included cases |
| --- | ---: | --- |
| PN2D | 19 | Zero bias, forward I-V, reverse BV, and 16 variants |
| MOS / Gate | 4 | Three gate inputs and BVMethods Full Breakdown |
| Schottky | 1 | Forward I-V |
| BJT | 1 | BJT M1 |

The 25 inputs correspond to 23 numerical CTest tests because the three
gate inputs share a test. SDS runs frozen inputs prepared from the reference
regressions. Each case stages its CMD, PAR and grid files. The frontend
generates the stage JSON from those inputs and the arguments in the catalog.
The Sentaurus Script tab shows the archived original CMD.
The package catalog lists the CTest ID and device label for each input.
See the [regression guide](../tests/regression/README.md) to enable
additional source tests such as BJT M0, SLOT LDMOS BVDS, and SLOT LDMOS Id-Vg.

## Using the workbench

界面默认使用英文，可通过「设置」菜单或工具栏的语言图标切换。应用会保存显示语言。
算例列表按器件类型筛选，选项为全部、PN2D、MOS / 栅极、肖特基和 BJT。
名称以 PN2D 开头的算例归入 PN2D，以 BJT 开头的算例归入 BJT。
准备新算例目录时会写入与 CTest 共用的器件标签。
「文件」「仿真」「设置」菜单下方的图标工具栏提供相同操作，悬停可查看说明。
从「文件 → 退出」可关闭工作台。「帮助」菜单提供离线使用文档和求解器版本信息。
用 Ctrl 或 Shift 多选算例，从「仿真」菜单或工具栏选择「运行选中」开始串行批跑。
「Stop Queue」取消等待中的算例，当前求解结束后可以关闭窗口。
单跑时进度条以动画表示求解仍在进行。批跑时进度条按已处理的算例计数，
状态栏实时接收求解器发送的当前阶段和最后接受的偏压。
点击算例可查看曲线、三角网格、末态场量、日志及只读的 Sentaurus 原始脚本。
所有算例的曲线默认以端子内压为横轴。曲线工具栏可选外压、独立切换 X/Y 轴的线性或对数坐标，
并设置线型和标记。自动标记让只有一个数据点的曲线仍然可见。对数坐标省略非正数，
缺少内压时可切换外压。
曲线、网格和末态云图的工具栏都可用 +、− 围绕当前视图中心缩放。启用放大镜后，
左键拖框放大，右键拖框缩小。Home 恢复初始视图范围。
网格和末态云图两页均支持顺时针或逆时针旋转 90° 和复位。
同一次运行的两幅图共享方向，坐标轴以 x′、y′ 标记旋转后的方向。「区域」下拉菜单
按区域名和材料列出可勾选项，在两页同步显示或隐藏区域，并保留当前缩放和云图色标范围。
缺少区域名称时显示区域 ID。「边界」叠加可见区域的器件外轮廓和区域交界线。
在云图页勾选「网格」可叠加可见区域的三角单元边线。
查看已有结果时，先选择对应算例，再点击「打开已有运行」并选择运行目录。
工作台核对算例输入哈希，随后读取已保存的结果。首次打开有结果的图形页时，
工作台才加载绘图库，Matplotlib 缓存存放于 `%LOCALAPPDATA%/VelaTCAD/matplotlib`。
也可用 `SDS.exe --open-run <算例 ID> "<运行目录的绝对路径>"` 直接打开。
内部性能验收可将 `VELA_WORKBENCH_TIMINGS` 设为可写的 JSON Lines 文件路径。

## 随包结果

带结果的 Windows 包启动后在内置算例列表直接打开归档结果。同一算例的结果挂在现有项下，
补充的算例以归档结果供查看。可按器件类型筛选。一个算例有多次运行时，在结果区选择运行。

曲线页可选择 PLT 文件和端子。网格和云图页默认打开末态 VTU，也可选择末态
HDF5 TDR 或 PVD 快照。快照按归档中的序号显示。日志页可切换求解日志和
Workbench 节点日志。仅输入校验的运行可查看输入脚本和日志。
归档结果以只读方式打开。`sds-defaults.json` 的 `default_results_path` 指向包内
结果目录。用户设置文件可用同名字段指定其他结果目录，其相对路径以用户设置文件所在目录
为基准。将字段设为空字符串可关闭自动加载。

## 用户配置

首次启动会创建 `%LOCALAPPDATA%/VelaTCAD/sds-settings.json`。从「设置」菜单选择
「打开配置文件」可编辑此文件。修改后保存并重启工作台。也可用
`SDS.exe --config "<配置文件的绝对路径>"` 读取另一份配置。

```json
{
  "language": "en",
  "font_size": 10,
  "log_level": "debug"
}
```

- `language` 支持 `en` 和 `zh-CN`。
- `font_size` 支持 9 至 16 磅的整数，用于控件、日志、脚本和绘图文字。
- `log_level` 支持 `debug`、`info`、`warning` 和 `error`，控制算例的主日志，
  例如 BVMethods 的 `n5_des.log`。日志页直接显示这份文件。正常运行的各级日志均包含
  启动命令、运行头和总结。`debug` 和 `info` 记录已接受的偏压点，`info` 省去
  常规求解器明细。`warning` 和 `error` 进一步限制文件输出，状态栏仍显示实时进度。
  启动失败也记录在同一份主日志中。各阶段的原始诊断存于运行工作子目录。

配置值无效时，界面会提示并使用默认值，原文件会保留供修改。

## 源码启动

从当前 worktree 根目录执行。开发机需要 MSYS2 UCRT64 Python、
Tkinter、Matplotlib 及准备参考算例所用的回归依赖。

```powershell
$env:Path = "D:\msys64\ucrt64\bin;D:\msys64\usr\bin;$env:Path"
cmake --preset windows-ucrt64-release-sentaurus2022
cmake --build --preset windows-ucrt64-release-sentaurus2022 --target sd-sim vela_example_runner sentaurus_import
python scripts/vela_workbench.py --stage-cases build/vela-workbench-cases
python scripts/vela_workbench.py --cases build/vela-workbench-cases --launcher build-release/sentaurus2022/sd-sim.exe --runs build/workbench-runs
```

已有 `sentaurus_u2022_12` 常数配置的 Vela runtime 时，可以将
`--launcher` 指向该运行包的 `sd-sim.exe`，直接试用原型。

`--stage-cases` 使用与 CTest 相同的输入准备逻辑。工作台额外传入
`--plot-final-only`，省去每个接受点的常规云图输出。命令要求新的目录，
可用不同路径重新准备算例。省略 `--runs` 时，运行记录存放于
`%LOCALAPPDATA%/VelaTCAD/runs`。每次运行创建独立目录并校验输入哈希。
脚本页展示仓库中的 Sentaurus 源文件或参考输入，供只读查看和复制。
SDevice 命令文件用不同颜色显示段落关键字、注释、文件名字符串、数值、占位符和预处理指令。
工作台求解使用回归准备的 GRD/DAT 输入。已有算例库可继续运行，
重新准备算例库后即可在界面查看原始脚本。
「达到目标」来自退出码、阶段计划与 `run_manifest.json`，参考回归仍通过
CTest 执行。

分阶段的算例按扫描端子绘制电流曲线。网格和云图支持 Vela 输出的 ASCII
及未压缩内嵌二进制 Tri3 VTU。没有区域 ID 的旧结果仍可显示完整网格和场量。
BVMethods 达到漏极电流停止阈值即为正常结束，工作台单独显示该状态。

## Ubuntu 26.04 源码启动

在 Ubuntu 原生环境中构建 Linux 版求解器。图形界面需要 Python 的 Tkinter、
Pillow ImageTk 和 Matplotlib。Ubuntu 系统软件包分别为 `python3-tk`、
`python3-pil.imagetk` 和 `python3-matplotlib`。中文绘图需要系统有支持
中日韩文字的字体，例如 `fonts-noto-cjk`。

```bash
cmake -S . -B build-linux26 -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DVELA_PHYSICAL_CONSTANTS_PROFILE=sentaurus_u2022_12
cmake --build build-linux26 --target sd-sim vela_example_runner sentaurus_import --parallel 2
python3 scripts/vela_workbench.py --stage-cases build-linux26/sds-cases
python3 scripts/vela_workbench.py --cases build-linux26/sds-cases \
  --launcher build-linux26/sd-sim --runs build-linux26/sds-runs
```

在桌面会话中运行最后一条命令。自动化也可以使用 `xvfb-run` 测试 Tk 窗口。
Linux 命令行运行包可按 [SDevice 运行包指南](sdevice_packaging.md) 生成。
Windows ZIP 使用 PE 可执行文件和 DLL。Linux 图形发行包需要单独打包并验证
ELF 程序、共享库及 Tk 图形依赖。

## RHEL 8 x86_64 archive

Build and extract the RHEL 8 runtime using the
[SDevice packaging guide](sdevice_packaging.md). In the RHEL 8 build environment,
use Python 3.12 with Tkinter, Pillow, Matplotlib and Nuitka, with the C compiler
and `patchelf` on PATH. The package includes the two compiled frontends, the
native solver, the bundled oneMKL libraries and the prepared case catalog.

```bash
python scripts/package_vela_workbench_linux.py \
  --runtime /path/to/extracted/vela --output build/sds-rhel8
```

Extract the resulting `SDS-rhel8-x86_64.tar.gz` and run `./SDS` from the extracted
directory in an X11 desktop session. The application uses `~/VelaTCAD` for
preferences and run outputs by default.

## Windows ZIP

求解器使用 MSYS2 UCRT64 Release 构建。GUI 和 SDevice 前端用独立的
Windows x64 CPython 3.12 构建，需在该解释器中安装 Nuitka 和 Matplotlib。
The Python interpreter selected by CMake also needs the case preparation
dependencies, including NumPy, h5py, and jsonschema. See the
[regression guide](../tests/regression/README.md).
Nuitka 首次构建时会下载 Zig 工具链。设置 `$nuitkaPython` 为此
解释器路径，设置 `$mklRoot` 为本机 oneMKL 2026.1 安装目录。

```powershell
cmake --preset windows-ucrt64-release-sentaurus2022 "-DVELA_SDS_NUITKA_PYTHON=$nuitkaPython" "-DVELA_SDS_MKL_ROOT=$mklRoot"
cmake --build --preset windows-ucrt64-release-sentaurus2022 --target sds_package
```

Supply both paths at configure time to enable the on-demand `sds_package`
target. It builds the solver and import tools first. The preset writes
`SDS-windows-x64.zip` and `SDS/SDS.exe` under
`build-release/sentaurus2022/sds-package/`. A later build replaces the
previous package after the new package passes its checks.

To bundle a grouped Workbench export, also configure
`-DVELA_SDS_DEFAULT_RESULTS=<extracted archive directory>`. Packaging copies the
result files used by SDS and writes a portable startup configuration.

解压整个 `SDS-windows-x64.zip` 后，双击其中的 `SDS.exe`。目录包带有
已编译的 GUI 和 SDevice 前端、Tk、绘图库、`sd-sim`、只读算例库和
oneMKL 顺序运行时。打包程序会检查最终 ZIP 及其内嵌 ZIP 格式归档中的
Python 源码、字节码和 zipapp 文件。Sentaurus 原始输入仍作为算例资料提供。
启动器为 BJT M1 和 BVMethods 设置随包 PARDISO 所用的库路径。内部发行的
测试记录应注明使用的 `sd-sim` 版本和验证过的 Windows 环境。

### Windows package validation

On 2026-11-24, the Windows ZIP with device-type filtering was validated on
a ThinkPad T470p running Windows 10 x64. The bundled `sd-sim` reported
Vela 0.1.0 with solver revision `65b9b4b0`. Validation covered extraction
and launch, a PN2D zero-bias run, and opening both the saved PN2D and
BVMethods results. All 25 packaged inputs had one device label each.

ZIP SHA-256 `5465d59c6c81b5b7217156271ea270d78d19d297d423c814b840ab22e21a29c6`.
