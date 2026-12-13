# rmesh 0.3.0 与 Gmsh 4.15.2 功能差距

2026-12-13。依据 [Gmsh 官方手册](https://gmsh.info/doc/texinfo/gmsh.html)、本地 19 个 crate 和 CLI 往返测试。以生成可交给 FEM/FVM 求解器的网格为目标。这里的“部分”表示有可用的受限实现，“缺失”表示本版没有相应公开功能。优先级是开发建议，不是已完成承诺。没有查阅 Gmsh 源码。

## 最值得先修的实际问题

在项目根目录执行以下命令可复现。

```powershell
.\target\release\rmesh.exe msh3 examples/generated/cavity.msh roundtrip.msh
```

|观察项|输入|回写|
|---|---|---|
|表面物理组|10、20、30、40，名称 patch_10 等|1，名称 boundary|
|体物理组|1，名称 domain|2，名称 domain|
|几何|28 个节点，72 个四面体，体积 0.875|相同计数与体积|

几何检查通过时，内腔与外壁仍可能丢失区分。当前可直接使用 cdt3 生成的 MSH 和带 patch 列的 CSV。需要保留编号时避免从 msh3 再导出。参见 [Gmsh 物理组](https://gmsh.info/doc/texinfo/gmsh.html#Elementary-entities-vs-physical-groups)、[本地输入解析](../crates/rmesh-io/src/reader.rs)、[混合导出](../crates/rmesh-io/src/mixed.rs)和[约束域导出](../crates/rmesh-io/src/plc.rs)。

## 自几何到求解器的差距

|能力与手册入口|本地现状|关键缺口|
|---|---|---|
|[几何实体](https://gmsh.info/doc/texinfo/gmsh.html#Geometry-module)|部分。点集、单环、三角壳|按维度和编号组织的点、曲线、曲面、体，有向边界及网格节点到实体的归属，独立 1D 网格|
|[实体建模与导入](https://gmsh.info/doc/texinfo/gmsh.html#t16)|缺失|曲线和曲面参数化、布尔运算、分割、STEP/IGES/BREP。Gmsh 相关操作使用 OpenCASCADE，纯自研方案需独立评估工作量|
|[离散曲面重网格](https://gmsh.info/doc/texinfo/gmsh.html#t13)|部分。OBJ 三角面与合法性检查|STL 读入、重复点合并、特征边分类、曲面分片和参数化、表面重网格|
|[非结构化二维算法](https://gmsh.info/doc/texinfo/gmsh.html#Choosing-the-right-unstructured-algorithm)|部分。平面点集 Delaunay、单环耳切加翻边|多孔域、内部约束线、曲面网格、推进前沿、按尺度分裂和塌缩|
|[非结构化三维算法](https://gmsh.info/doc/texinfo/gmsh.html#Choosing-the-right-unstructured-algorithm)|部分。闭壳、凹域、空腔、允许加点的共形恢复|任意内部约束、通用混合边界恢复、大规模局部更新、并行插点。HXT 是 Gmsh 的并行路线之一|
|[嵌入实体](https://gmsh.info/doc/texinfo/gmsh.html#t15)|缺失|内嵌点、线、面与周围单元共形。多个嵌套壳现按奇偶删除，不能表达相邻材料的共用界面|
|[局部网格尺寸](https://gmsh.info/doc/texinfo/gmsh.html#Specifying-mesh-element-sizes)|部分。体积场闭包、全局上限、单球区及半径边长比|统一 1D/2D/3D 的目标边长 h，按点、曲率、边界距离、背景网格及场组合控制。现有重心采样可能漏掉小区域|
|[各向异性](https://gmsh.info/doc/texinfo/gmsh.html#t17)|缺失|张量度量场、方向性加密和适配。沿 Z 分层只有一个固定方向|
|[结构化映射](https://gmsh.info/doc/texinfo/gmsh.html#t6)|部分。矩形、长方体和直线拉伸|沿曲线控制节点数与偏置、Transfinite 曲面和体映射、旋转与多块相容划分|
|[四边形和混合单元](https://gmsh.info/doc/texinfo/gmsh.html#t11)|部分。贪心合并、规则块顶层金字塔过渡|全局配对、四边形主导重构、一般四边形边界与四面体自动过渡。不能把 Gmsh 的结构化拉伸或细分当作任意 CAD 一键高质量全六面体|
|[二维边界层](https://gmsh.info/doc/texinfo/gmsh.html#index-BoundaryLayer)和[法向挤出](https://gmsh.info/doc/texinfo/gmsh.html#index-gmsh_002fmodel_002fgeo_002fextrudeBoundaryLayer)|部分。平面沿 Z 等比增厚|沿选定边界曲线铺层，按曲面法向挤出。工程上还需处理拐角、层间碰撞、间隙和局部厚度限制|
|[周期网格](https://gmsh.info/doc/texinfo/gmsh.html#t18)|缺失|平移或旋转主从实体、节点双射及变换矩阵，细化和导出仍保持一致|
|[质量评价](https://gmsh.info/doc/texinfo/gmsh.html#index-gmsh_002fmodel_002fmesh_002fgetElementQualities)|部分。方向、平均比、紧凑度、半径边长比|缩放雅可比、角度和畸变分布、最差单元定位。当前正体积与凸性检查不足以证明整个映射有效|
|[高阶及 FEM 接口](https://gmsh.info/doc/texinfo/gmsh.html#x6)|缺失。六类主单元均为线性|二阶连接、共享边中点、曲边回投与优化、积分点、基函数、雅可比及方向映射|
|[物理组](https://gmsh.info/doc/texinfo/gmsh.html#Elementary-entities-vs-physical-groups)|部分。cdt3 支持正整数面分组|任意名称、多组成员关系、区域号、内部界面和读写、重组、细化、拉伸时的标签传递|
|[MSH 4.1](https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format)|部分。MSH 2.2 子集、legacy VTK、OBJ 子集、CSV|实体块、非连续全局编号、周期信息、分区、节点和单元场。导出前需能报告目标格式会丢失的数据|
|[分区](https://gmsh.info/doc/texinfo/gmsh.html#t21)|缺失|按单元邻接图平衡分区、界面拓扑、幽灵单元、稳定的全局到局部编号。与加速生成的并行算法是两项工作|
|[应用层](https://gmsh.info/doc/texinfo/gmsh.html)|部分。Rust API 和 CLI|参数化脚本、C/Python 等接口、GUI、视图与后处理、插件、ONELAB 求解器联动。对网格内核优先级较低|

## 推荐顺序与验收

1. **v0.4 数据可信性。** 增加可带元数据的模型层，保留现有 Mesh 和 HybridMesh 作为数值存储。区分几何实体、物理组及局部下标。先修 MSH 2.2 往返，再做 4.1 ASCII 的 Entities、Nodes、Elements、PhysicalNames。使用有同号不同维实体、稀疏节点编号、一实体多组、两个材料共面的测试件。保留各组成员、名称、面积与体积，无法无损导出时明确告警。
2. **v0.5 约束与多域。** 二维带孔和嵌入线先行，随后让三维内部面区分外壁、空腔、材料界面。验收两个相邻立方体共享一套界面节点，两个体都保留，界面两侧法向相反，细化后区域号和面组不丢失。
3. **v0.6 尺寸与优化。** 统一边长场，先做距离、阈值、盒区和最小值组合。新增局部翻转、塌缩和薄片检测，配套最差单元编号、质量分位数、耗时和内存基准。用小于初始单元的加密区检查漏采样。
4. **按下游分支推进。** CFD 优先二维壁面层、三维法向棱柱层、周期面与非正交度、偏斜度报告。结构 FEM 优先 Tri6、Tet10、曲边回投和雅可比检查。非正交度等是本项目的 FVM 需求，不假定 Gmsh 提供了完整求解器验收。
5. **持续改善性能。** 先为现有全局扫描建立 1k、5k、10k 点基线，记录生成时间、峰值内存与失败案例，再引入点定位、局部空腔和增量邻接。CAD 内核、并行、分区及 GUI 分别立项。

本次只做功能核对和一个文件往返实验，没有运行 Gmsh、比较两者性能或修改生成算法。
