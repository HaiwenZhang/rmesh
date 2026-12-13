# rmesh 0.6.0

**rmesh · Rust Mesh Engine**

面向有限元（FEM）与有限体积（FVM）的 Rust 网格生成引擎。主命令为 rmesh，对应 Cargo 包 rmesh-cli。CAD 入口为 rmesh-cad。

Rust 2024 网格生成工具，采用 Apache-2.0。19 个本地 crate，仅使用 Rust 标准库。支持二维三角形、四边形和三维四面体、六面体、三棱柱、金字塔。相同维数的单元可以混合。

## 0.6.0 快速入口

[七项开发与验收记录](docs/v0.6.md) · [九份网格](examples/generated/v06) · [CAD 0.5.0](integrations/solidcore/README.md)

新增保面前沿回滚、局部 Delaunay 薄片改善、独立障碍物、棱柱与四面体过渡、方向场六面体、装配接触分割和 Morton 排序。百万级点云验证可用 cargo run --release --locked -p rmesh-cli --example million 复现。各功能适用范围见版本说明。

## 0.5.0 功能回顾

[命令、算法、验收与限制](docs/v0.5.md) · [保面剖分和边界层样例](examples/generated/v05) · [圆柱质量修复结果](integrations/solidcore/examples/cylinder-angle8.msh)

支持局部空腔保面重建、边界层厚度自适应、二面角修复和强制验收。新增 STEP 刚体映射实例与 MSH 4.1 二进制读写、周期配对及三类结果场往返。精细圆柱样例的 6123 个四面体全部通过 8° 至 172° 二面角和 0.1 平均比检查。

## 0.4.0 功能回顾

**[新功能、命令、适用边界和性能实测](docs/v0.4.md)** · [新样例](examples/generated/v04) · [算法手册](docs/algorithms/README.md)

新增保面体剖分、局部空腔搜索、二面角优化、多环孔洞、STL / PLY 导入、三角曲面法向层、四面体转全六面体、局部加密与逆合并、Tri6 / Tet10 和 MSH 4.1 ASCII。CAD 前端支持刚性实例、多材料共享界面、尺寸场、节点投影和薄片修复。主工作区的 19 个 crate 仍只使用标准库和彼此的本地接口。

## SolidCore CAD 集成预览

[rmesh-cad 使用说明](integrations/solidcore/README.md) · [集成计划](docs/solidcore-development-plan.md)。独立 CAD 工作区负责 STEP 检查、曲面离散和四面体生成。SolidCore 及其传递依赖只用于 CAD 工作区。

## 四面体局部优化

```powershell
.\target\release\rmesh.exe cdt3 examples/cavity.obj optimized.msh --flip-target 0.6 --flip-passes 12
```

cdt3 默认不翻转。提供 --flip-target Q 时对低于目标值的四面体执行局部拓扑优化，Q 的取值范围为 (0,1]。遵守现有重心体积场和半径边长比上限。不能进一步改善时会报告剩余数量，优化后的体网格不保证严格满足空球条件。需要强制导出门槛的 STEP 用户参见 [rmesh CAD 0.5.0](integrations/solidcore/README.md)。

## 快速运行

在 Windows x64 解压版中打开 PowerShell，设置 `$rmesh = ".\rmesh.exe"`。从源码运行时使用下面的命令，已在 Rust 1.99 上验证。

```powershell
cargo build --release --offline --locked
$rmesh = ".\target\release\rmesh.exe"
& $rmesh --help
```

先生成两块四边形，再沿 Z 轴拉伸。高度 0 到 1 生成六面体，1 到 2 用金字塔过渡到四面体。最后细化一次，输出共 196 个单元，总体积为 4。

```powershell
& $rmesh quad "2,1,2,1" base.msh
& $rmesh transition base.msh transition.vtk --levels "1,2" --refine 1 --faces faces.csv
& $rmesh vtk transition.vtk transition.msh
```

[已生成的示例](examples/generated) 中有 6 个单类型 MSH 文件、[二维混合网格](examples/generated/pair.msh)、[渐变层](examples/generated/layers.vtk)、[过渡层](examples/generated/transition.vtk)和[面表](examples/generated/transition.csv)。VTK 文件可用 ParaView 打开，混合导出器还写入单元标量 quality。

## 新增三维约束生成 cdt3

从封闭三角表面生成共形 Delaunay 四面体网格，支持凹域、嵌套空腔、分离实体和边界分组。允许通过 Steiner 点细分输入边、面。此命令和无约束点云命令 tet 分开使用。

```powershell
& $rmesh cdt3 examples/concave.obj concave.msh --max-volume 0.08
& $rmesh cdt3 examples/cavity.obj cavity.msh --max-ratio 1.5 --faces cavity.csv
& $rmesh cdt3 examples/box.obj local.msh --local "0.2,0.2,0.2,0.55,0.01" --budget 128
& $rmesh cdt3 examples/facing.obj facing.msh
```

|参数|含义|
|---|---|
|--max-volume V|四面体全局体积上限，单位是坐标单位的三次方。|
|--local "x,y,z,r,V"|一个球内使用更小的体积上限。按四面体重心采样，过小的球可能没有采样点。可与全局上限同时使用。|
|--max-ratio R|外接球半径与最短边之比上限，无量纲。此指标不能排除所有薄片单元。|
|--budget N|约束恢复和自适应细化共用的新增点上限，默认 256。超限报错，不写入未完成网格。|
|--faces file.csv|有向面表，多一列 patch，内部面标为 0，外表面和内腔采用输入分组。|

可输入三角 STL、PLY 或 OBJ。OBJ 输入使用以下子集。每行一个 v x y z 或 f i j k，顶点编号从 1 开始，面必须为三角形，可用 g 正整数 指定后续面编号，默认为 1。每条边必须恰有两个相邻三角形，要求顶点唯一、全部被使用、表面无自交。面绕序可不一致。嵌套壳按奇偶规则判定实体与空腔，不支持开放材料界面或多材料区域属性。

建议输出 .msh，原始表面编号写成二维物理组 patch_N，三维域统一为 1。直接输出 .vtk 仅含体单元。从 MSH 转到 legacy VTK 时不保留原边界编号。cdt3 不接受 --refine 或 --smooth，以免通用后处理破坏约束。

这是小规模模型的基础实现。三维插点使用局部邻接搜索，退化回退和约束核查仍有全局扫描。尖锐特征、尺度差异大或极薄几何可能导致预算耗尽或数值失败。没有任意 PLC 的终止保证。详见 [实现及局限](docs/algorithms/README.md) 与 [约束生成测试](tests/volume.rs)。

## 生成与转换

```powershell
& $rmesh tri examples/square.txt square.msh --smooth 1
& $rmesh polygon examples/l-shape.txt shape.msh
& $rmesh tet examples/cube.txt cube.msh
& $rmesh hex "2,1,1,4,2,2" block.msh
& $rmesh pyramid examples/pyramid.txt pyramid.msh
& $rmesh extrude shape.msh prism.msh --levels "0,0.2,1"
& $rmesh recombine examples/pentagon.txt mixed.msh --quality 0.4
& $rmesh layers mixed.msh layers.vtk --layer "0.05,1.2,5"
& $rmesh msh2 mixed.msh refined.vtk --refine 1
& $rmesh msh3 block.msh block.vtk --faces block.csv
```

|命令|输入和限制|
|---|---|
|tri、tet|XY 或 XYZ 点集，生成凸包内 Delaunay 单元。三维插点沿邻接图定位与更新。|
|polygon|按边界顺序列出 XY 顶点，首尾不重复。支持凹角、单个无自交闭环，不支持孔。|
|quad、hex|参数依次为各轴长度和各轴划分数，起点为原点，均匀划分。|
|pyramid|五行 XYZ。前四点为环绕底面的凸四边形，从尖顶看逆时针，最后一点为尖顶。|
|recombine|简单多边形文本或纯三角形 MSH/VTK。按质量从高到低合并，允许保留三角形。阈值范围 0 到 1。|
|extrude|二维 MSH/VTK 或多边形文本。levels 为严格递增的 Z 坐标序列。三角形变三棱柱，四边形变六面体。|
|layers|与 extrude 同类输入，从 Z=0 开始。layer 依次为首层厚度、相邻层厚度比、层数。|
|transition|纯四边形 MSH/VTK。levels 为六面体顶面和过渡层顶面高度，满足 0 < seam < top。|
|msh2、msh3、vtk|读取二维或三维 MSH 2.2 和 4.1 ASCII 与二进制子集，或从 legacy ASCII VTK 自动判断维数。|

点文件每行一个顶点，空白分隔，# 后为注释。XY 网格的 Z 必须为零。坐标有限且点唯一，非零绝对值在 1e-30 至 1e30。建议先缩放到单位尺度。输出父目录必须存在，已有输出会被覆盖。

- --refine N 对全网格细化 N 轮，CLI 限制细化至 200 万个单元。--smooth N 仅用于纯三角形和纯四面体。后处理不保证维持 Delaunay 性质。
- MSH 支持 ASCII 和小端二进制 2.2 线性单元子集，以及 4.1 ASCII 与二进制子集，具体限制见版本说明。VTK 读取 legacy ASCII 的传统 CELLS 表和线性单元，写出 3.0 ASCII。**msh2、msh3 直接回写 MSH 且不细化或平滑时**，保留物理名称、节点和单元原编号、边界元素和标签，遇到额外数据段会拒绝有损回写。VTK 转换、细化和其他几何操作仍只保留几何与主单元，不继承全部原组和场。cdt3 和 CAD 体生成使用边界组，通用几何导出使用 1 boundary 和 2 domain。
- --faces out.csv 输出零基 owner、neighbour、面节点及 owner 向外的面积向量。边界的 neighbour 为空。MSH 节点编号为 CSV 节点编号加一，主单元编号为 CSV 编号加边界面数再加一。
- 当前支持凸单元与近似共面的四边形面。cdt3 可处理满足输入条件的凹域与空腔，普通 tet 只生成凸包，曲面挤出和二阶单元通过 normal、order2 与 CAD 专用路径处理。质量检查不能排除所有全局重叠、悬挂节点或求解器相关问题。

## 开发验证

```powershell
cargo test --workspace --locked --offline
cargo clippy --workspace --all-targets --locked --offline -- -D warnings
cargo fmt --all -- --check
cargo tree --workspace --locked --offline
```

[算法与质量](docs/algorithms/README.md) · [参考资料](docs/references/README.md) · [实现来源](docs/provenance/README.md) · [混合网格测试](tests/hybrid.rs)


