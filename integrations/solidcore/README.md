# rmesh CAD 0.2.0 · SolidCore 集成预览

这是与 rmesh 并列的 CAD 命令行入口。使用 [SolidCore 固定提交](https://github.com/tangency-labs/solidcore/tree/c5a2d69c0feb71427bc110ec65b7d39cd4531b9b) 的 STEP、几何和分析曲面网格接口。spade 只由 SolidCore 依赖。体网格沿用 rmesh 的共形 Delaunay 和细化逻辑。

## 精细圆柱验收

[精细网格](examples/cylinder-fine.msh) · [带编号的 FVM 面表](examples/cylinder-fine.csv) · [实测及依赖](verification.txt)

在 Windows 解压目录使用下列命令复现。源码目录则用 target/release/rmesh-cad.exe。

```powershell
.\rmesh-cad.exe volume examples/cylinder.step my-fine.msh --chord 0.01 --size 6 --max-volume 4 --budget 60 --flip-target 0.1 --min-quality 0.06 --max-volume-error 0.005 --faces my-fine.csv
```

|指标|翻转前|翻转后|
|---|---:|---:|
|节点数|2311|2311|
|四面体数|5830|5740|
|边界三角面数|4522|4522|
|最低平均比|2.7242 × 10⁻¹¹|0.061762|
|平均比低于 1e-6|76|0|
|平均比低于 0.1|159|53|
|相对 CAD 体积误差|0.20336%|0.20336%|

在同一次生成的结果上进行 9 轮局部优化，接受 8 次 2→3、98 次 3→2、8 次 4→4 翻转。每个操作保持局部有向边界，三组边界标签 74、78、82 的面数分别为 4154、184、184。优化不移动节点。最终最大单元体积约 3.839 mm³。两次运行的 MSH 与 CSV 分别逐字节相同。

**目标和门槛不同。** 0.1 是优化目标，0.06 是强制导出下限。此案例仍有 53 个单元未达到目标。将 --min-quality 改成 0.1 会拒绝导出。翻转仅保证接受的局部最差平均比改善，不保证严格 Delaunay 空球性质、满足任意角度要求或消除所有薄片。需要保持原剖分时使用 --flip-passes 0，质量检查仍生效。

## Windows x64 上使用

在解压目录运行以下命令。输出文件必须尚不存在，输出目录必须存在。所有生成坐标为毫米，面积为平方毫米，体积为立方毫米。

```powershell
$cad = ".\rmesh-cad.exe"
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
- 接受 UTF-8 文本 STEP 的上游可识别子集，只导出单个直接关联明确长度单位的独立实体。检测到重复 ID、上游拒绝项、未知单位、多个实体、装配实例记录或缺失面时不生成部分网格。inspect 可报告多个实体，未实现装配展开、实例定位和多材料。
- 读取与焊接不保证支持任意工业 CAD。尚无曲面回投重建、任意形状的误差认证或 CAD 编辑后持久拓扑命名。STEP 编号可能因重新保存文件而改变。面积与体积报告仅是检查项。现有体算法仍扫描全部单元，先用小模型验证。
- MSH 组保真路径仅适用于配套 rmesh 的 msh2/msh3 到 .msh 且没有改变拓扑或平滑的转换。其他几何处理不承诺继承原始编号与场数据。


## 性能与风险

旧版同一精细圆柱曾耗时约 192 秒。本版两次完整 Release 命令在本机分别约 6.04 秒和 5.88 秒，包含 STEP 导入、离散、体剖分、质量优化、MSH 和 CSV 写出。历史结果是单次记录，不能作为通用加速比。新版本仍逐个扫描四面体寻找冲突，数据规模扩大后成本可能很高。表面网格与 CAD 的全局最大偏差未认证。

两套工作区均保留独立锁文件，SolidCore 固定版本不变。rmesh 没有直接依赖 spade。
