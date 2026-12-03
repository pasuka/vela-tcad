"""Chinese translations for the workbench's English interface."""

CASE_NAMES = {"pn2d_ci_0v": "PN2D Zero Bias", "pn2d_ci_iv": "PN2D Forward I–V"}

GUIDE_EN = """SDS User Guide

Run a case
Select a built-in case and choose Run Current. Use Ctrl or Shift to select multiple cases, then choose Run Selected. Stop Queue cancels the cases waiting to run. The current case can finish and save its results.

Open and inspect results
Use Device type to filter the sample list. Select a case and choose File → Open Saved Run to open existing results.

When default results are configured, SDS opens the saved case list at startup. Use the source selector to switch between archived results and built-in cases. Select a run if a case has more than one, then use the result selectors for curve file, terminal, mesh or field snapshot, and log file.

Use + and − on the plot toolbars to zoom around the center. In rectangle zoom mode, drag with the left button to zoom in or with the right button to zoom out. Home restores the original view. In Curve, choose inner or outer voltage, axis scales, line style and markers. Log scales omit non-positive values.

In the Mesh and Final Field toolbars, use ↶, ↷ or 0° to rotate or reset both views. Use Regions to show or hide individual regions in both views. Select Boundaries to overlay the device outline and the interfaces between regions. In Final Field, select a field and turn on Mesh to overlay the triangle edges.

Find run files and settings
Use the Log tab for the main run log and the Sentaurus Script tab for read-only syntax highlighting of the original input. File → Open Run Folder opens the full set of artifacts. Change the language or open the configuration file from Settings.
"""

GUIDE_ZH = """SDS 使用文档

运行算例
选中内置算例后点击「运行当前」。按 Ctrl 或 Shift 可选中多个算例，再点击「运行选中」。「停止队列」会取消等待中的算例，当前算例继续运行并保存结果。

打开和查看结果
通过「器件类型」筛选算例。选中算例后，从「文件 → 打开已有运行」选择运行目录。

配置默认结果后，SDS 启动时直接打开已有算例列表。可在「归档结果」和「内置算例」之间切换。一个算例有多次运行时，先选运行，再切换曲线文件、端子、场图快照或日志。

绘图工具栏的 +、− 围绕图形中心缩放。启用框选缩放后，左键拖框放大，右键拖框缩小。房子图标恢复初始视图。在曲线工具栏可切换内压和外压、X/Y 轴比例、线型和标记。对数坐标会省略非正数。

「网格」和「末态云图」页的绘图工具栏中，↶、↷ 和 0° 可同步旋转或复位两页视图。使用「区域」下拉菜单可在两页同步显示或隐藏各区域。勾选「边界」可叠加器件外轮廓和区域交界线。在末态云图页可选择物理量，也可勾选「网格」叠加三角单元边线。

查找文件和设置
在「日志」页可查看主日志，在「Sentaurus 脚本」页可只读查看和复制带高亮的原始输入。从「文件 → 打开运行目录」可查看完整输出。从「设置」菜单可切换语言或打开配置文件。
"""

ZH = {
    "Semiconductor Device Simulator": "半导体器件仿真器",
    "File": "文件",
    "Exit": "退出",
    "Simulation": "仿真",
    "Help": "帮助",
    "Documentation": "文档",
    "About SDS": "关于软件",
    "Close": "关闭",
    "Desktop workbench for semiconductor device simulations with sd-sim.": "基于 sd-sim 的半导体器件仿真工作台。",
    "Solver version {} ({})": "求解器版本 {}（{}）",
    "Run Current": "运行当前",
    "Run Selected": "运行选中",
    "Stop Queue": "停止队列",
    "Open Run Folder": "打开运行目录",
    "Could not open the run folder: {}": "无法打开运行目录：{}",
    "Open Saved Run": "打开已有运行",
    "Open Workbench Project": "打开 Workbench 工程",
    "Cases": "算例",
    "Archived result": "归档结果",
    "Archived results": "归档结果",
    "Run": "运行",
    "Could not load default results: {}": "无法加载默认结果：{}",
    "Input check": "输入校验",
    "Curve file": "曲线文件",
    "Terminal": "端子",
    "Snapshot": "快照",
    "Snapshot {}": "快照 {}",
    "Final VTU": "末态 VTU",
    "Final TDR": "末态 TDR",
    "Log file": "日志文件",
    "Workbench node {}": "Workbench 节点 {}",
    "Input script unavailable.": "找不到输入脚本。",
    "Could not open Workbench project: {}": "无法打开 Workbench 工程：{}",
    "Could not read Workbench result: {}": "无法读取 Workbench 结果：{}",
    "{} total current (A/µm)": "{}总电流 (A/µm)",
    "Settings": "设置",
    "Open Settings File": "打开配置文件",
    "Switch to English": "切换到 English",
    "Using defaults. Check the settings file: {}": "正在使用默认设置。请检查配置文件：{}",
    "Could not save the language: {}": "无法保存显示语言：{}",
    "Could not open the settings file: {}": "无法打开配置文件：{}",
    "Could not open run for {}: {}": "无法打开 {} 的运行结果：{}",
    "Built-in cases": "内置算例",
    "Device type": "器件类型",
    "All": "全部",
    "MOS / Gate": "MOS / 栅极",
    "Schottky": "肖特基",
    "No matching cases": "没有匹配的算例",
    "Case": "算例",
    "Status": "状态",
    "PN2D Zero Bias": "PN2D 零偏",
    "PN2D Forward I–V": "PN2D 正向 I–V",
    "PN2D Reverse BV": "PN2D 反向击穿",
    "Gate: Zero Barrier": "栅极·零势垒",
    "Gate: Positive Barrier": "栅极·正势垒",
    "Gate: Work Function": "栅极·功函数",
    "Schottky Forward I–V": "肖特基正向 I–V",
    "BVMethods Full Breakdown": "BVMethods 完整击穿",
    "Curve": "二维曲线",
    "Mesh": "网格",
    "Final Field": "末态云图",
    "Log": "日志",
    "Sentaurus Script": "Sentaurus 脚本",
    "Voltage": "电压坐标",
    "Inner voltage": "内压",
    "Outer voltage": "外压",
    "Linear": "线性",
    "Log10": "对数",
    "Line style": "线型",
    "Marker": "标记",
    "Solid": "实线",
    "Dashed": "虚线",
    "Dash-dot": "点划线",
    "Dotted": "点线",
    "Automatic": "自动",
    "No marker": "无标记",
    "Circle": "圆形",
    "Rectangle": "矩形",
    "Triangle": "三角形",
    "Diamond": "菱形",
    "Zoom In": "放大",
    "Zoom Out": "缩小",
    "Log scales omit non-positive values.": "对数坐标已省略零值和负值。",
    "No points can be displayed with the selected log scales.": "当前对数坐标下没有可显示的点，请切回线性坐标。",
    "Inner voltage unavailable. Select outer voltage.": "该运行缺少内压数据，请切换到外压。",
    "Inner voltage unavailable for some points.": "部分数据点缺少内压，可切换到外压查看。",
    "Rotate Left 90°": "逆时针转 90°",
    "Rotate Right 90°": "顺时针转 90°",
    "Reset Rotation": "复位方向",
    "Show Mesh": "显示网格",
    "Regions": "区域",
    "Show All": "显示全部",
    "Hide All": "隐藏全部",
    "Region {}": "区域 {}",
    "Show Boundaries": "显示边界",
    "Boundaries": "边界",
    "Original Sentaurus input · read only": "原始 Sentaurus 输入 · 只读",
    "Original script unavailable. Prepare a new case catalog.":
        "当前算例库缺少原始脚本，请重新准备算例库。",
    "Field": "物理量",
    "Potential": "电势",
    "Electric field magnitude": "电场幅值",
    "Electron density": "电子浓度",
    "Hole density": "空穴浓度",
    "Net doping": "净掺杂",
    "Showing the end of the log. Open the run folder for the full log.":
        "仅显示日志末尾。完整日志见运行目录。",
    "No curve available": "当前运行尚无曲线",
    "No mesh available": "当前运行尚无网格",
    "No final field available": "当前运行没有可显示的末态场量",
    "Could not read curve: {}": "无法读取曲线：{}",
    "Could not read mesh or field: {}": "无法读取网格或场量：{}",
    "Could not read original script: {}": "无法读取原始脚本：{}",
    "Anode": "阳极",
    "Drain": "漏极",
    "Swept terminal": "扫描端子",
    "{} inner voltage (V)": "{}内电压 (V)",
    "{} outer voltage (V)": "{}外电压 (V)",
    "Anode total current (A/µm)": "阳极总电流 (A/µm)",
    "Swept terminal current (A/µm)": "扫描端子电流 (A/µm)",
    "Stage {} · {}": "第 {} 阶段 · {}",
    "Last accepted point": "最后接受点",
    "Final state": "末态",
    "Ready": "待运行",
    "Queued": "排队中",
    "Running": "运行中",
    "Target reached": "达到目标",
    "Current stop reached": "达到电流停止阈值",
    "Some stage targets were not reached": "求解未达到全部阶段目标",
    "Solver exited (code {})": "求解未完成（退出码 {}）",
    "Run failed: {}": "运行失败：{}",
    "Canceled in queue": "已取消排队",
    "Use Ctrl or Shift to select multiple cases": "可用 Ctrl 或 Shift 选择多个算例",
    "{}/{} cases processed": "已处理 {}/{} 个算例",
    "Running {}": "正在运行 {}",
    "Starting solver": "正在启动求解器",
    "Stage {} · last accepted bias {:.6g} V": "第 {} 阶段 · 最后接受偏压 {:.6g} V",
    "Batch finished": "批次结束",
    "Queue stopped": "队列已停止",
    "Finishing the current case before stopping the queue": "当前算例结束后停止队列",
    "Close the window after the current run finishes": "当前批次结束后可关闭窗口",
}
