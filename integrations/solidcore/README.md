# rmesh CAD 0.5.0 · SolidCore 集成预览

这是与 rmesh 并列的 CAD 命令行入口。使用 [SolidCore 固定提交](https://github.com/tangency-labs/solidcore/tree/c5a2d69c0feb71427bc110ec65b7d39cd4531b9b) 的 STEP、几何和分析曲面网格接口。spade 只由 SolidCore 依赖。体网格沿用 rmesh 的共形 Delaunay 和细化逻辑。

## 0.5.0 装配

[运行命令、限制与验证](../../docs/v0.6.md) · [部分接触 STEP](examples/partial.step) · [共享界面网格](../../examples/generated/v06/contact.msh)

复用同一实体的离散结果，分组处理间隔明确的零件。支持轴对齐八顶点长方体的部分接触，每面须有两个同源三角形。样例中两个区域的公共面积为 450 mm²。合成的千实例测试位于 tests/v05.rs。

## 0.4.0 验收

[可复现命令与限制](../../docs/v0.5.md) · [圆柱](examples/cylinder-angle8.msh) · [面表](examples/cylinder-angle8.csv) · [映射装配 STEP](examples/mapped.step) · [二进制网格](examples/mapped.msh)

精细圆柱的最低平均比为 0.111299，二面角范围为 8.006° 至 165.494°。--repair 由两阶段共用，--min-dihedral 8 在导出前检查线性四面体。assembly 现在支持 MAPPED_ITEM 刚体实例，volume 与 assembly 可用 --binary 写出二进制 MSH 4.1。

## 常用命令

本页命令以集成目录为当前目录。Windows 包在项目根目录提供两个 EXE，进入 integrations/solidcore 后将 $c 设置为 ../../rmesh-cad.exe。输出必须使用新文件名。

```powershell
$c = if (Test-Path .\target\release\rmesh-cad.exe) { ".\target\release\rmesh-cad.exe" } else { "..\..\rmesh-cad.exe" }
& $c sample assembly pair.step
& $c assembly pair.step pair.msh
& $c surface examples/cylinder.step field.obj --size 6 --curvature 25 --chord 0.25 --field "5,0,10,2,1"
& $c volume examples/cylinder.step projected.msh --size 6 --chord 0.25 --max-volume 15 --order2 --project --flip-target 0.45 --max-volume-error 0.0001
& $c volume examples/cylinder.step repaired.msh --chord 0.01 --size 6 --max-volume 4 --budget 60 --min-quality 0.1 --flip-target 0.1 --max-volume-error 0.005 --repair 128 --dihedral 8 --min-dihedral 8 --faces repaired.csv
```

### 固定边界下的质量修复（0.2 与 0.3 历史记录）

[修复后网格](examples/cylinder-repaired.msh) · [FVM 面表](examples/cylinder-repaired.csv) · [旧版对照](examples/cylinder-fine.msh) · [验证记录](verification.txt)

|同一精细圆柱|0.2.0|0.3.0 加点和二面角优化后|
|---|---:|---:|
|节点 / 四面体|2311 / 5740|2332 / 5800|
|有向边界三角形|4522|4522|
|最低平均比|0.061762|0.100707|
|平均比低于 0.1|53|0|
|最小 / 最大内部二面角|1.434° / 177.292°|4.925° / 172.928°|
|有二面角超出 8° 至 172°|346|69|
|相对体积误差|0.20336%|0.20336%|

修复时增加 21 个内部点。自动回归按节点坐标、定向面与物理编号逐项比较了新旧边界。--repair 是允许额外增加的内部点数上限，默认 0，独立于边界恢复的 --budget。在原翻转停滞后，尝试体内和从边界向内的候选点，生长可见空腔，只有成功通过局部检查才重连。--dihedral 是改善目标，保护之前的最低平均比，但不承诺每个角都达标。--min-quality 是强制门槛。翻转及额外加点均可能失去严格 Delaunay 性质。

### STEP 装配和材料

[双材料 STEP](examples/assembly.step) 和 [MSH 4.1](examples/assembly.msh) 由两个相邻单位立方体组成。assembly 处理多实体和通过 ITEM_DEFINED_TRANSFORMATION 关联的刚性层级。读取几何和坐标系使用 SolidCore。将同一坐标的节点统一为一个 ID，对具有相同顶点集、相同轮廓且严格共面的接触面使用一致三角化。全体区域一起恢复边界，跨面时根据相邻区域对传播材料编号。每个接口只写一份，保留两侧所属组。每个区域用实例序号、STEP 项号与可取得的材料名或体名命名。

装配不执行任意布尔切分，不处理重叠零件、上述长方体以外部分重合且未预分割的面、柔性装配、缩放、镜像和非匹配网格。几何缝合依靠浮点坐标严格重合，不做基于任意距离的自动焊接。装配命令只提供线性 4.1 输出。inspect 显示的是定义的局部包围盒和装配相关记录数，不能把记录数当作实例数。

### 尺寸场、二阶与投影

- --field X,Y,Z,R,H 可以多次提供。球内目标 H，球外按距离以 0.3 斜率过渡，多个场和 --size 取较小值。--curvature DEG 从 SolidCore 取得每面一个内部采样点的两主曲率，按最大绝对曲率估算弦长并扩展到边中点样本，以 0.25 斜率传播。两者需 --size，作用于表面离散，不是连续曲率上界或体内误差估计器。
- --msh41 输出线性 4.1 ASCII。--order2 自动启用 4.1，将 Tri3、Tet4 升级为 Tri6、Tet10，共用中边节点。--project 仅用于二阶，使用 SolidCore 在裁剪面或多个关联面的公共边上找最近点。若缺少归属或改动超过公差则拒绝。没有移动全部原始角点，不接受二阶网格同时输出线性面 CSV。
- 每个 Tet10 的 Jacobian 行列式是关于参考坐标的三次多项式。使用 20 个 Bernstein 系数的浮点下界检测，无法确认正性时拒绝。用系数积分计算曲边体积。--min-quality 和 --max-volume 针对线性母网格，--max-volume-error 核对实际输出的总体积。无法用总体积保证局部 CAD 偏差。
- [投影圆柱](examples/cylinder10.msh) 共 944 个二阶节点、408 个 Tet10。510 个边节点坐标发生变化。实际体积约 1570.683773 mm³，与 CAD 的差约 0.00717%。同一组参数去掉 --flip-target 0.45 时，存在无法通过 Jacobian 检查的候选，测试要求拒绝输出。
- --preserve-faces 锁定上游生成的三角壳，禁止分裂其原三角形。只适用于通过保面检查的构型，不与改变约束的体加密及后处理组合。

## Windows x64 上使用

在集成目录运行以下命令，源码目录用上文的 $c 替换可执行路径。输出文件必须尚不存在，输出目录必须存在。所有生成坐标为毫米，面积为平方毫米，体积为立方毫米。

```powershell
$cad = $c
& $cad inspect tests/fixtures/block.step
& $cad surface tests/fixtures/block.step my-block.obj
& $cad volume tests/fixtures/block.step my-block.msh --faces my-block.csv
& $cad volume tests/fixtures/block.step my-sized.msh --size 10
& $cad sample cylinder my-cylinder.step
& $cad volume my-cylinder.step my-cylinder.msh --chord 0.25 --size 6 --max-volume 15 --faces my-cylinder.csv
```

|命令或参数|含义|
|---|---|
|sample block 或 cylinder|用 SolidCore 构造长方体或圆柱并写入 STEP。|
|inspect|报告零件、失败项、装配相关记录数、单位比例、拓扑计数、包围盒、源面 ID 和可用的 CAD 体积估计。|
|surface|用 solidcore-tess 的分析模式对整件模型离散并焊接，导出带数字面组的 OBJ。当前仅接受闭合表面。|
|volume|对经过验证的三角壳运行现有体剖分，导出 MSH 2.2 ASCII。面物理组编号取 STEP 源面 ID，组名为 patch_N，三维域统一为 1。|
|--chord|传给 SolidCore 的目标弦差，默认 0.1 mm。不能将它当作最终体积误差的保证。|
|--size|请求曲面目标边长。传入时使用 Shaped，省略时平面采用 Compact。可能因曲率或上游限制产生更密网格。|
|--max-volume|限制四面体体积。省略时只恢复边界。降低它不能消除已离散的曲面逼近误差。|
|--budget|体网格恢复与细化新增点上限，默认 256。该参数不限制曲面节点数和初始体剖分时间。|
|--flip-target|尝试提高低于该平均比的四面体质量，取值 (0,1]。省略时等于 --min-quality，最终目标至少为导出门槛。|
|--flip-passes|局部翻转轮数上限，默认 12。设置为 0 禁用翻转。|
|--max-volume-error|网格和 CAD 体积相对误差的强制上限。0.005 代表 0.5%。启用时缺失 CAD 体积也会拒绝写出。此值不等同于曲面最大距离误差。|
|--min-quality|最小四面体平均比允许值，范围 (0,1]，默认 1e-6。低于阈值则拒绝写出。它仅防止极端薄片，工程标准需根据求解器设定。|
|--faces|附带面表，owner、neighbour 和节点使用零基局部编号，面积向量从 owner 朝外，内部面 patch 为 0，边界面采用 STEP 源面 ID。|

## 从源码构建

在源码包的 rmesh/integrations/solidcore 目录执行。需要 Rust stable 和 Windows MSVC 链接环境。首次构建需要联网，SolidCore 的优化编译可能占用数 GB 内存。固定进程的工具链，避免依赖目录中的工具链文件触发无关的 WASM 安装。

```powershell
$env:RUSTUP_TOOLCHAIN = "stable"
$env:CARGO_NET_GIT_FETCH_WITH_CLI = "true"
$env:RUSTC = rustup which rustc
$cargo = rustup which cargo
& $cargo fetch --locked
& $cargo build --release --locked --offline
& $cargo test --release --locked --offline
& $cargo clippy --release --locked --offline --all-targets -- -D warnings
& $cargo tree -i spade --depth 1 --locked --offline
$cad = ".\target\release\rmesh-cad.exe"
& $cad inspect tests/fixtures/block.step
```

根 Cargo.lock 与集成目录中的 Cargo.lock 独立。无 CAD 的 rmesh 在根目录构建。集成包中保留第三方许可与通知，见 licenses/。构建时仅通过 Cargo 获取上游，不需要本地安装 SolidCore、Gmsh 或 TetGen。

## 首轮验收和局限

- 手写长方体 STEP 与 SolidCore 写出的样件分别测试。手写样件为 10 × 20 × 30 mm，六面源编号 43、70、89、104、119、130。默认 17 个四面体，总体积 6000 mm³，总面积 2200 mm²。--size 10 的样例为 44 个四面体。
- 圆柱半径 5 mm、高 20 mm。粗网格 cylinder.msh 使用上面的粗网格参数，442 个四面体，最低平均比约 0.123，离散体积约 1526.11 mm³。相对 CAD 体积约有 2.845% 的误差。该演示用于验证接口，未达到精细几何验收标准。忽略 --max-volume 可能出现近零质量单元。
- 接受 UTF-8 文本 STEP 的上游可识别子集，surface 和 volume 只导出单个直接关联明确长度单位的独立实体。检测到重复 ID、上游拒绝项、未知单位、多个实体、装配实例记录或缺失面时不生成部分网格。多实体使用 assembly 命令，详见上文。
- 读取与焊接不保证支持任意工业 CAD。尚无完整 CAD 曲面重建、任意形状的误差认证或 CAD 编辑后持久拓扑命名。STEP 编号可能因重新保存文件而改变。面积与体积报告仅是检查项。冲突搜索已局部化，但每次边界恢复仍要核查全局约束。
- MSH 4.1 的实体组和节点映射可经 msh41 往返，支持周期配对及三类结果场往返，未覆盖分区信息。
