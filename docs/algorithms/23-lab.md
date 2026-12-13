# 23　把理论变成可以复现的 rmesh 实验

本篇是实践课。目的不是做出最漂亮的截图，而是学会在程序返回成功时继续问“它到底满足了哪个数学条件”。阅读时可与 [D · 140–159](sources.md#d)、[T01 · 26–32](sources.md#t01)、[P16 · 9–16](sources.md#p16)、[P07 · 8–11](sources.md#p07) 对照。下列运行结果来自本地 rmesh 0.3.1。CAD 部分明确标注为既有验证记录。

## 1. 准备和读数

在项目根目录打开 PowerShell。若已使用 Windows 发行包，直接把 `$r` 设为解压后的 rmesh.exe。使用新建目录，以免覆盖已有研究文件。

```powershell
cargo build --release --offline --locked
$r = (Resolve-Path .\target\release\rmesh.exe).Path
$lab = New-Item -ItemType Directory -Path ("lab-" + [guid]::NewGuid().ToString("N"))
& $r --version
& $r --help
```

- `points` 包括输入点和新增点。`cells` 只计主单元，MSH 的 Elements 总行数还可能包括边界单元。
- `boundary` 和 `interior` 是外边界面数与内部面数，二维中为边数。`measure` 随维数表示面积或体积。
- `min_quality` 是最低形状分数，越大越好。`radius_edge` 是最大半径边长比，越小越好。`largest` 指最大体积，不是最长棱。
- `edge_splits`、`face_splits` 是恢复事件，`adaptive` 是自适应请求数。自适应请求本身也可能选择边中点，所以不要把 edge_splits 当作全部中点操作。

## 2. 平面实验：检查单元 0 的通量闭合

```powershell
& $r tri examples/square.txt "$lab/square.msh" --faces "$lab/square.csv"
Import-Csv "$lab/square.csv" | Where-Object { $_.owner -eq '0' -or $_.neighbour -eq '0' }
& $r polygon examples/l-shape.txt "$lab/L.vtk" --refine 1
```

方形本次有 5 点、4 片、4 条边界边和 4 条内部边。单元 0 三条面的向量为 $(0,-1)$、$(-0.55,0.45)$ 和 $(0.55,0.55)$。逐列相加为 $(0,0)$。若查询的是 neighbour 为 0 的行，应先反号。全部单元中未归一化残差的最大模约 $5.55\times10^{-17}$。这是双精度舍入量级，不是精确算术中的漏流。

L 形细化一次为 15 个点、16 个三角形、12 条外边、18 条内边。核对 $3\times16=12+2\times18$，面积和为 3。试把 `polygon` 改成 `tri` 再观察缺口，理解为什么点集和约束环不能混用。

## 3. 体实验：空腔是不是被错误填满

```powershell
& $r cdt3 examples/cavity.obj "$lab/hollow.msh" --faces "$lab/hollow.csv"
& $r cdt3 examples/cavity.obj "$lab/hollow-q.msh" --max-ratio 1.5
& $r cdt3 examples/facing.obj "$lab/facing.msh"
& $r cdt3 examples/concave.obj "$lab/L3.msh" --max-volume 0.08
```

|输入和选项|节点|四面体|边界面|总体积|最坏半径边长比|最低平均比|
|---|---:|---:|---:|---:|---:|---:|
|cavity 默认|22|54|36|0.875|2.179449|0.334190|
|cavity 比值上限 1.5|28|72|48|0.875|1.190238|0.595275|
|facing 默认|13|12|18|0.625|5.100260|0.252715|
|concave 体积上限 0.08|38|96|66|3|3.194117|0.315803|

这些数值用于本次版本的固定样例。算法升级后，共球破局或顺序可能改变计数，应该继续对比覆盖、方向、编号、误差和强制约束。比如 concave 最大体积实测 0.0625，满足体积要求，但 3.194117 的半径边长比表示没有同时获得很强的形状界。

**核对空腔的四组面积**　外盒底面与顶面各 1，侧面 4，内腔 6 个边长 0.5 的正方形共 1.5。程序导出的组 10、20、30、40 应依次为 1、1、4、1.5。内腔法向从材料指向孔内。以下脚本按三分量向量求面面积，跳过内部面。

```powershell
$area = @{}
Import-Csv "$lab/hollow.csv" | ForEach-Object {
    if ($_.neighbour -eq '') {
        $x = [double]$_.sx
        $y = [double]$_.sy
        $z = [double]$_.sz
        $area[$_.patch] += [Math]::Sqrt($x*$x + $y*$y + $z*$z)
    }
}
$area.GetEnumerator() | Sort-Object Name
```

本次实测四组均吻合，54 个体的逐单元面积向量残差均为 0。若边界面计数正确但四组面积不符，应先查恢复时子面继承与文件 ID 映射。

**有意触发一次失败**

```powershell
& $r cdt3 examples/cavity.obj "$lab/should-not-exist.msh" --budget 0
$LASTEXITCODE
Test-Path "$lab/should-not-exist.msh"
```

应出现边界恢复预算耗尽、非零退出码，且新文件不存在。此处失败是正确行为。不能悄悄输出外部凸包。facing 案例另外触发两次缺边和三次缺面恢复，适合测试这两条代码分支。

## 4. 混合网格实验：检查过渡层内部是否开裂

```powershell
& $r quad "2,1,2,1" "$lab/base.msh"
& $r transition "$lab/base.msh" "$lab/transition.vtk" --levels "1,2" --refine 1 --faces "$lab/transition.csv"
```

本次得到 91 节点、196 体，其中四面体 168、六面体 16、金字塔 12。外面数 96，内面数 366。核对 $4\times168+6\times16+5\times12=96+2\times366=828$。外面积为 $2(2\times1+2\times2+1\times2)=16$。逐单元向量闭合通过。若面数偏大而总体积仍为 4，通常要排查是否把共享面拆成两张外壁。

## 5. CAD 圆柱实验：两个误差源

对应 [SolidCore 集成说明](../../integrations/solidcore/README.md) 和[已保存的实测记录](../../integrations/solidcore/verification.txt)。这是既有案例复盘。CAD 工程独立构建，首次需要按集成说明取依赖。

```powershell
$cad = (Resolve-Path .\integrations\solidcore\target\release\rmesh-cad.exe).Path
$step = ".\integrations\solidcore\examples\cylinder.step"
& $cad inspect $step
& $cad volume $step "$lab/cylinder.msh" --chord 0.01 --size 6 --max-volume 4 --budget 60 --flip-target 0.1 --min-quality 0.06 --max-volume-error 0.005 --faces "$lab/cylinder.csv"
```

圆柱 $r=5$、高 20，解析体积 $500\pi$。已保存的精细网格体积约 1567.601924，相对偏差约 0.20336%。体内翻转前后几何边界不动，体积也应不变。低于 $10^{-6}$ 的单元由 76 降为 0，低于 0.1 的仍有 53 个。硬门槛 0.06 通过不等于达到全部 0.1。改变 --chord 主要改变几何近似，改变 --flip-target 主要改变组合优化。若将这两个参数同时变化，就难以解释误差来源。

## 6. 把一次演示变成回归

每次记录输入摘要、坐标单位、命令、构建版本、线程、输出计数、面组、最差单元、几何误差和失败原因。对平移、旋转、等比缩放、顶点置换、环绕序倒转分别生成变形测试。缩放 $s$ 后应同时调边长 $s$、面积 $s^2$、体积 $s^3$。薄片的无量纲平均比不应变化。

将测试按目的分栏：纯几何不变量、容差内误差、确定性、耗时及内存。只有输入与输出约束相同，才适合比较性能。参考 [pipeline](../../tests/pipeline.rs)、[hybrid](../../tests/hybrid.rs)、[volume](../../tests/volume.rs) 和 [STEP](../../integrations/solidcore/tests/step.rs)。

[返回专题目录](README.md) · [来源、页码与版本](sources.md)
