# 文献地图与版本核对

[专题总目录](README.md) · [完整文件清单与 SHA-256](data/sources.csv) · [四边形案例表](data/quad-cases.csv)

## 如何从笔记找回原文

例如专题中的 **D · 153** 指 D 文件在阅读器里的第 153 个页面，纸面上印的是 136。目录、扉页、版权页、空白页全部计入，统一从 1 开始。落到本文的对应条目后，可用下方的文件名在本地目录查找。不同排版的论文不得直接套用页码。

三份主文献位于 rmesh 的上一级资料目录。T 系列位于 TetGen-Papers/PDF，P 系列沿用 papers 的原始编号，P04s 为补充材料。文件清单的 file 列相对资料目录。链接优先采用本地下载记录中与哈希对应的来源。不保证外部链接永久有效，页码与版本以本地文件为准。

|范围|文件数|不同内容|去重页数|
|---|---:|---:|---:|
|D、F、S|3|3|1261|
|TetGen-Papers，含 research|32|26|739|
|papers，含 SI|19|19|1753|
|合计|54|48|3753|

所有文件共 3,907 页。SHA-256 去重仅合并逐字节相同的文件。Rm02、Rm09、Rm19 分别为 T02、T09、T19 的镜像，Rs08、Rs10、Rs18 分别等同 T08、T10、T18。Rm11 是 13 页版本，T11 是 22 页版本，保留两套页码。T01 与 T02、T32 与 P15 各有内容关联，不能将同一工作的不同版本视为独立样本。

## 解析和证据使用

使用 [Firecrawl pdf-inspector](https://github.com/firecrawl/pdf-inspector) Python 包 1.27.2 在本地运行 process_pdf，逐份核对页数，再使用 extract_pages_markdown 建立逐页文本。原生 API 的页面下标与本笔记的物理页码分开记录。以 PyMuPDF 辅助校核页面、书签和补充表格。全篇自动解析不等于逐行人工复核。本系列围绕算法章节、定义、证明前提、反例、关键图表和下游接口作专题阅读，未逐式重证每篇文献。

- T04 被归为文本 PDF 但原生 Markdown 为空，字符映射损坏。使用同一工具的本地强制 OCR 重新读取 22 页。另重读 T03 的第 12、13、58、152、153 页和 F 第 562 页，共 28 页。OCR 数学符号须回原页核实，尤其是根号、上下标、绝对值和不等号。T04 第 8、11、13、17 页另按渲染页核对，并与 T03 第 83–85 页交叉阅读。第 11、13、17 页即使经 OCR 仍有乱码，切勿将机械转写作为公式依据。
- P04s 的逐页 Markdown 有 10 张失败页返回空串。使用 pdf-inspector 的 extract_text 与原页文本对照，确认这 10 个模型的失败标记和编号。其余 1,104 页的四边形数、两类不规则点数和最低 SICN 各自前后共 8 个值，已用两路提取结果逐行比较。
- 全部 PDF 均保留在资料库，提取的原文与临时渲染在仓库外。目录内是中文归纳、独立推导、原创示意图和结构化统计。图片示意不是原书插图。本文不重发原书、附带源程序或整篇全文。
- 读者使用“重点页”做选读。下列条目是导航与适用性提示，数值结论应随同相应专题中的前提理解。书中的理论、现有实现和拟议改进不是同一层次。

## 三份主文献

<a id="d"></a>

### D　Delaunay Mesh Generation

Cheng、Dey、Shewchuk · 404 页 · 2013 · 电子版 ISBN 978-1-58488-731-7

**重点页**　48–69 平面与提升，140–165 细化，186–259 体与权重，262–385 曲面。

把空球、局部特征尺寸、装填论证和对偶拓扑串联起来。每个保证先找算法版本及其角度和输入条件。　**对应专题**　[03](./03-delaunay.md)、[05](./05-refinement-2d.md)、[08](./08-refinement-3d.md)、[10](./10-weighted.md)、[11](./11-restricted.md)

<a id="f"></a>

### F　Finite Element Mesh Generation

Daniel S. H. Lo · 642 页 · 2015 · 电子版 ISBN 978-1-4822-6687-0

**重点页**　33–98 几何工具，99–348 生成，349–450 优化与并行，451–590 工程方法。

在相同几何上比较映射、前沿、树、球装填与混合法。检查搜索、相交和恢复步骤的隐藏成本。　**对应专题**　[01](./01-complexes.md)、[14](./14-fronts.md)、[16](./16-hex.md)、[19](./19-systems.md)、[20](./20-adapt-merge.md)

<a id="s"></a>

### S　Delaunay Refinement Mesh Generation

Jonathan Richard Shewchuk · 215 页 · 1997 · CMU-CS-97-137

**重点页**　49–89 平面细化，91–132 三维推广，133–151 实现，154–201 精度。

跟踪一次失败外心插入的父子关系，再比较二维和三维的距离递推。旧版分析需与后续工作对照。　**对应专题**　[02](./02-predicates.md)、[05](./05-refinement-2d.md)、[08](./08-refinement-3d.md)、[19](./19-systems.md)

## TetGen、边界恢复与相关理论

<a id="t01"></a>

### T01　TetGen, a Delaunay-Based Quality Tetrahedral Mesh Generator

Hang Si · 36 页 · [相关出版页](https://doi.org/10.1145/2629697) · [原文入口](https://albertsk.org/wp-content/uploads/2011/12/si-atms-2015-10-1145_2629697.pdf)

**重点页**　8–15 表示与插点，16–25 恢复与细化，26–32 实验。

把导航、谓词、点序、恢复和质量改进按调用次序拆开。适合做端到端检查表。　**对应专题**　[03](./03-delaunay.md)、[07](./07-recovery.md)、[08](./08-refinement-3d.md)、[09](./09-quality-flips.md)

<a id="t02"></a>

### T02　TetGen, Towards a Quality Tetrahedral Mesh Generator

Hang Si · 32 页 · WIAS 1762 · [原文入口](https://www.wias-berlin.de/preprint/1762/wias_preprints_1762.pdf)

**重点页**　6–11 句柄与局部操作，12–21 谓词和恢复。

2013 年技术预印本。重点看定向局部视图如何把跨面和绕棱导航转化为置换。与 T01 不是独立验证数据。　**对应专题**　[07](./07-recovery.md)、[19](./19-systems.md)

<a id="t03"></a>

### T03　Three Dimensional Boundary Conforming Delaunay Mesh Generation

Hang Si · 159 页 · [相关出版页](https://doi.org/10.14279/depositonce-4807) · [原文入口](https://webdoc.sub.gwdg.de/ebook/dissts/Berlin_TU/Si2008.pdf)

**重点页**　37–80 边界相容，81–96 目标尺度，97–124 CDT。

区分用于 Voronoi 有限体积的边界相容条件与一般受约束四面体化。参考点规则及反例适合构造测试。　**对应专题**　[06](./06-plc.md)、[07](./07-recovery.md)、[08](./08-refinement-3d.md)、[18](./18-fvm.md)

<a id="t04"></a>

### T04　Adaptive Tetrahedral Mesh Generation by Constrained Delaunay Refinement

Hang Si · 22 页 · WIAS 1176 · [相关出版页](https://doi.org/10.1002/nme.2318) · [原文入口](https://www.wias-berlin.de/preprint/1176/wias_preprints_1176.pdf)

**重点页**　6–8 候选与接受，9–15 分析，16–20 算例。

用保护球限制过近插点。缺段修复不能被一般接受规则永远挡住。本件 OCR 必须结合原图和 T03 第 4 章。　**对应专题**　[08](./08-refinement-3d.md)

<a id="t05"></a>

### T05　3D Boundary Recovery by Constrained Delaunay Tetrahedralization

Hang Si、Klaus Gärtner · 30 页 · WIAS 1530 · [相关出版页](https://doi.org/10.1002/nme.3016) · [原文入口](https://oa.tib.eu/renate/bitstreams/213b4269-9a27-4733-9508-08ded2f9e79b/download)

**重点页**　12–15 段策略，16–19 面和队列。

先使一维骨架满足恢复需要，再给缺失面构造两个相容半腔。重点看空腔外壳失败时怎样扩张。　**对应专题**　[07](./07-recovery.md)

<a id="t07"></a>

### T07　Incrementally Constructing and Updating Constrained Delaunay Tetrahedralizations with Finite-Precision Coordinates

Hang Si、Jonathan R. Shewchuk · 18 页 · [相关出版页](https://doi.org/10.1007/s00366-013-0331-0) · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/cdtupdate.pdf)

**重点页**　5–8 半腔，8–14 事件翻转，15–17 实验对照。

有限精度下不同算法有不同故障模式。比较局部重剖分的边界一致性与翻转时序，不能只测成功率。　**对应专题**　[02](./02-predicates.md)、[07](./07-recovery.md)

<a id="t08"></a>

### T08　Higher Quality Tetrahedral Mesh Generation for Domains with Small Angles by Constrained Delaunay Refinement

Jonathan R. Shewchuk、Hang Si · 21 页 · WIAS 1976 · [相关出版页](https://doi.org/10.1145/2582112.2582138) · [原文入口](https://www.wias-berlin.de/preprint/1976/wias_preprints_1976.pdf)

**重点页**　5–12 松弛半径与定理，17–21 证明。

质量差的体不一定都可以继续分裂。把锐角附近允许残留的坏体独立统计，不能删除失败行后宣称全域合格。　**对应专题**　[08](./08-refinement-3d.md)

<a id="t09"></a>

### T09　Constrained Delaunay Tetrahedral Mesh Generation and Refinement

Hang Si · 37 页 · WIAS 1372 · [相关出版页](https://doi.org/10.1016/j.finel.2009.06.017) · [原文入口](https://www.wias-berlin.de/preprint/1372/wias_preprints_1372.pdf)

**重点页**　11–20 约束构造，21–31 细化与测试。

把恢复完成的 CDT 作为进一步自适应插点的输入。检查新点插入对既有边界的破坏与再恢复。　**对应专题**　[07](./07-recovery.md)、[08](./08-refinement-3d.md)

<a id="t10"></a>

### T10　Tetrahedral Mesh Improvement Using Moving Mesh Smoothing and Lazy Searching Flips

Dassi、Kamenski、Si · 16 页 · WIAS 2270 · [原文入口](https://www.wias-berlin.de/preprint/2270/wias_preprints_2270.pdf)

**重点页**　4–5 速度，6–9 可逆翻转与调度。

用连续点移动配合离散连接变化，理解为什么单轮重心平滑不能替代组合优化。　**对应专题**　[09](./09-quality-flips.md)、[13](./13-metric.md)

<a id="t11"></a>

### T11　Tetrahedral Mesh Improvement Using Moving Mesh Smoothing Lazy Searching Flips and RBF Surface Reconstruction

Dassi、Kamenski、Farrell、Si · 22 页 · WIAS 2373 · [相关出版页](https://doi.org/10.1016/j.cad.2017.11.010) · [原文入口](https://www.wias-berlin.de/preprint/2373/wias_preprints_2373.pdf)

**重点页**　7–10 翻转，10–13 RBF，14–20 实验。

在 T10 的优化思路上比较曲面重建和边界点回投。工程上要限制投影分支和移动距离。　**对应专题**　[09](./09-quality-flips.md)、[12](./12-cad-surface.md)、[13](./13-metric.md)

<a id="t12"></a>

### T12　Mesh Smoothing An MMPDE Approach

Huang、Kamenski、Si · 13 页 · WIAS 2130 · [原文入口](https://www.wias-berlin.de/preprint/2130/wias_preprints_2130.pdf)

**重点页**　4–8 网格能量、导数与运动。

离散网格泛函对节点求导可以给出更新速度。连续能量下降与离散步长下保持不翻转需分开测试。　**对应专题**　[13](./13-metric.md)

<a id="t13"></a>

### T13　The Existence of Triangulations of Non-Convex Polyhedra without New Vertices

Hang Si · 25 页 · WIAS 1329 · [原文入口](https://www.wias-berlin.de/preprint/1329/wias_preprints_1329.pdf)

**重点页**　7–13 正则分割，14–21 内部面和存在定理。

用提升后的棱约束给出不增点分割的充分条件。判断算法失败和判断数学不存在不同。　**对应专题**　[06](./06-plc.md)、[10](./10-weighted.md)

<a id="t14"></a>

### T14　On Indecomposable Polyhedra and the Number of Interior Steiner Points

Goerigk、Si · 24 页 · WIAS 2142 · [原文入口](https://www.wias-berlin.de/preprint/2142/wias_preprints_2142.pdf)

**重点页**　3–6 反例族，14–18 内部点构造。

比较 Schönhardt、Bagemihl 及推广族。几何可见范围改变后，内部点需求可以改变。　**对应专题**　[06](./06-plc.md)

<a id="t15"></a>

### T15　On Tetrahedralisations of Reduced Chazelle Polyhedra with Interior Steiner Points

Si、Goerigk · 22 页 · WIAS 2190 · [原文入口](https://www.wias-berlin.de/preprint/2190/wias_preprints_2190.pdf)

**重点页**　6–9 约化构型，9–14 构造证明，15–16 推广。

从两组斜交棱和内部辅助点布局看固定外壳造成的约束。不应推导成全局固定预算。　**对应专题**　[06](./06-plc.md)

<a id="t16"></a>

### T16　On Monotone Sequences of Directed Flips Triangulations of Polyhedra and Structural Properties of a Directed Flip Graph

Hang Si · 41 页 · WIAS 2554 · [原文入口](https://www.wias-berlin.de/preprint/2554/wias_preprints_2554.pdf)

**重点页**　10–15 翻转图，16–25 序列，26–38 结构与应用。

提升高度为翻转定向。依赖图有环可能阻碍指定的消除顺序，适合检验无进展检测。　**对应专题**　[06](./06-plc.md)、[10](./10-weighted.md)

<a id="t17"></a>

### T17　On Decomposition of Embedded Prismatoids in R³ without Additional Points

Hang Si · 16 页 · WIAS 2602 · [原文入口](https://www.wias-berlin.de/preprint/2602/wias_preprints_2602.pdf)

**重点页**　3–8 嵌入、扭棱柱，9–14 证明。

底面凸的特定棱台可分成四面体和不可再分的扭棱柱。分解的终点未必全是四面体。　**对应专题**　[06](./06-plc.md)

<a id="t18"></a>

### T18　Anisotropic Finite Element Mesh Adaptation via Higher Dimensional Embedding

Dassi、Si、Perotto、Streckenbach · 15 页 · WIAS 2162 · [原文入口](https://www.wias-berlin.de/preprint/2162/wias_preprints_2162.pdf)

**重点页**　4–8 嵌入与恢复，8–14 数值例。

将解或梯度变化纳入嵌入，按误差而非单独按几何曲率确定局部层状网格。　**对应专题**　[13](./13-metric.md)、[17](./17-fem.md)

<a id="t19"></a>

### T19　A Curvature Adapted Anisotropic Surface Remeshing Method

Dassi、Si · 33 页 · WIAS 1850 · [原文入口](https://www.wias-berlin.de/preprint/1850/wias_preprints_1850.pdf)

**重点页**　7–15 六维曲面、局部操作，16–29 示例。

利用点与法向联合长度在三维中生成方向性三角形。需保留棱线两侧不连续法向。　**对应专题**　[12](./12-cad-surface.md)、[13](./13-metric.md)

<a id="t20"></a>

### T20　A Novel Surface Remeshing Scheme via Higher Dimensional Embedding and Radial Basis Functions

Dassi、Farrell、Si · 27 页 · WIAS 2265 · [原文入口](https://www.wias-berlin.de/preprint/2265/wias_preprints_2265.pdf)

**重点页**　5–9 嵌入与 RBF 条件数，10–14 回投。

无精确几何时重建隐式面，要验证样本尺度、矩阵条件和回投距离。　**对应专题**　[12](./12-cad-surface.md)、[13](./13-metric.md)

<a id="t25"></a>

### T25　Curvature-Adapted Remeshing of CAD Surfaces

Dassi、Mola、Si · 13 页 · [原文入口](https://www.sandia.gov/imr/Papers/20_IMR23_Dassi.pdf)

**重点页**　2–9 CAD 曲率与网格优化，10–13 结果。

把高维距离映射到 CAD 曲面的采样过程，区分实际节点位置和评价空间。　**对应专题**　[12](./12-cad-surface.md)、[13](./13-metric.md)

<a id="t30"></a>

### T30　Mesh Generation for Domains with Small Angles

Jonathan R. Shewchuk · 10 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/angle.pdf)

**重点页**　2–4 小角障碍，5–10 保护簇。

交替侵入能引发无穷二分。协调相邻子段长度并记录锐角豁免。　**对应专题**　[05](./05-refinement-2d.md)

<a id="t31"></a>

### T31　A Condition Guaranteeing the Existence of Higher-Dimensional Constrained Delaunay Triangulations

Jonathan R. Shewchuk · 10 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/cdt.pdf)

**重点页**　1–5 强 Delaunay，6–10 高维存在性。

普通空球不足以保证约束可同时出现。结合 T34 看共球条件被如何处理。　**对应专题**　[06](./06-plc.md)

<a id="t32"></a>

### T32　What Is a Good Linear Element Interpolation Conditioning and Quality Measures

Jonathan R. Shewchuk · 12 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/elem.pdf)

**重点页**　2–6 插值与梯度，7–12 条件数和指标。

小角、最大角和求解条件数不建立统一排序。P15 是更长的相关预印本。　**对应专题**　[09](./09-quality-flips.md)、[17](./17-fem.md)

<a id="t33"></a>

### T33　Updating and Constructing Constrained Delaunay and Constrained Regular Triangulations by Flips

Jonathan R. Shewchuk · 14 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/cdtflip.pdf)

**重点页**　2–8 增量更新，9–13 约束和翻转。

改变约束与点集要同步维护正则结构。实现事件排序时保留可验证顺序。　**对应专题**　[07](./07-recovery.md)、[10](./10-weighted.md)

<a id="t34"></a>

### T34　General-Dimensional Constrained Delaunay and Constrained Regular Triangulations I Combinatorial Properties

Jonathan R. Shewchuk · 58 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/cdtj1.pdf)

**重点页**　8–13 定义与反例，26–36 加权，44–54 存在性。

用遮挡、强棱保护与非一般位置处理给出一般理论背景。先弄清存在性再谈恢复。　**对应专题**　[04](./04-planar-cdt.md)、[06](./06-plc.md)、[10](./10-weighted.md)

<a id="rm11"></a>

### Rm11　Tetrahedral Mesh Improvement Using Moving Mesh Smoothing Lazy Searching Flips and RBF Surface Reconstruction

Dassi、Kamenski、Farrell、Si · 13 页 · [原文入口](https://arxiv.org/pdf/1703.07007)

**重点页**　2–5 移动与翻转，6–9 几何，10–13 结果。

与 T11 同题的另一排版版本，页码不同，不能作为两项独立实验累计。　**对应专题**　[09](./09-quality-flips.md)、[13](./13-metric.md)

## 扩展方法与数值计算

<a id="p01"></a>

### P01　A 2D Advancing-Front Delaunay Mesh Refinement Algorithm

Shankar P. Sastry · 32 页 · [原文入口](https://arxiv.org/pdf/1808.01539)

**重点页**　6–13 偏心与尺寸积分，17–28 侵入分析。

先在参考长度中均分特征，再控制推进点。选点与证明的间距条件不能拆开。　**对应专题**　[05](./05-refinement-2d.md)、[14](./14-fronts.md)

<a id="p02"></a>

### P02　Conforming restricted Delaunay mesh generation for piecewise smooth complexes

Darren Engwirda · 15 页 · [原文入口](https://arxiv.org/pdf/1606.01289)

**重点页**　3–9 受限循环，10–11 领圈与薄片，12–14 对比。

低维受限单纯形优先。通过曲线、曲面求交决定是否需要重新插入边界样本。　**对应专题**　[11](./11-restricted.md)、[14](./14-fronts.md)

<a id="p03"></a>

### P03　Fast Tetrahedral Meshing in the Wild

Hu、Schneider、Wang、Zorin、Panozzo · 17 页 · [原文入口](https://arxiv.org/pdf/1908.03581)

**重点页**　4–9 包络、插面、优化、过滤，10–14 实验。

容许近似三角汤与严格 CAD 边界恢复的输入合同不同。需追踪未成功嵌入的片。　**对应专题**　[12](./12-cad-surface.md)、[20](./20-adapt-merge.md)

<a id="p04"></a>

### P04　Quasi-structured quadrilateral meshing in Gmsh – a robust pipeline for complex CAD models

Reberol、Georgiadis、Remacle · 33 页 · [原文入口](https://arxiv.org/pdf/2103.04652)

**重点页**　8–16 方向与初始网格，18–27 拓扑和实验。

用四向场协调方向，先生成四边形主导结构再做盘替换。验收须兼顾角点有效性。　**对应专题**　[15](./15-quad.md)

<a id="p04s"></a>

### P04s　Quasi-structured quadrilateral meshing in Gmsh · Supplemental

Reberol、Georgiadis、Remacle · 1115 页 · [原文入口](https://www.hextreme.eu/data/quadqs2021_supplemental.pdf)

**重点页**　1 指标，2–115 Mambo，116–1115 ABC。

一页一模型。区分未生成、已生成但质量非正以及质量改善程度。可用 CSV 按编号定位。　**对应专题**　[15](./15-quad.md)

<a id="p05"></a>

### P05　Hex-Mesh Generation and Processing: a Survey

Pietroni 等 · 43 页 · [原文入口](https://arxiv.org/pdf/2202.12670)

**重点页**　2–9 原始、对偶与质量，10–22 生成，22–35 处理。

按块、片层、框架场和映射分类。六面体的几何有效性需要检查整个参数域。　**对应专题**　[16](./16-hex.md)

<a id="p06"></a>

### P06　Introduction to Finite Element Methods

Christian Clason · 118 页 · [原文入口](https://arxiv.org/pdf/1709.08618)

**重点页**　6–15 弱形式，28–59 相容有限元，61–97 非协调、混合及 DG。

从插值、装配和函数空间反推节点、边面、曲面几何与积分所需数据。　**对应专题**　[17](./17-fem.md)

<a id="p07"></a>

### P07　Finite volume schemes for diffusion equations introduction to and review of modern methods

Jérôme Droniou · 38 页 · [原文入口](https://arxiv.org/pdf/1407.1567)

**重点页**　8–11 两点式，12–17 多点，18–25 混合，26–35 单调性。

守恒、精度、强制性和最大值原理相互有区别。网格验收条件须依赖通量格式。　**对应专题**　[18](./18-fvm.md)

<a id="p08"></a>

### P08　The Virtual Element Method in 50 lines of MATLAB

Oliver J. Sutton · 15 页 · [原文入口](https://arxiv.org/pdf/1604.06021)

**重点页**　2–4 空间与投影，5–12 局部矩阵与稳定项。

从多边形单元看超越简单形函数的几何需求。首个回归应为仿射精确性。　**对应专题**　[17](./17-fem.md)

<a id="p09"></a>

### P09　JIGSAW-GEO (1.0): locally orthogonal staggered unstructured grid generation for general circulation modelling on the sphere

Darren Engwirda · 23 页 · [原文入口](https://arxiv.org/pdf/1611.08996)

**重点页**　4–10 球面交错和受限细化，10–20 优化，21–23 附录。

对偶边正交不保证交点居中。对球面要另查原始和对偶几何质量。　**对应专题**　[18](./18-fvm.md)

<a id="p10"></a>

### P10　A hybrid meshing framework adapted to the topography to simulate Atmospheric Boundary Layer flows

Gargallo-Peiró、Avila、Folch · 32 页 · [原文入口](https://arxiv.org/pdf/2206.07410)

**重点页**　5–12 地形，13–18 棱柱与优化，22–28 对比。

地形拟合度、壁面层质量与流动计算误差分别测量。层厚与表面分辨率相互制约。　**对应专题**　[16](./16-hex.md)、[18](./18-fvm.md)

<a id="p11"></a>

### P11　Anisotropic mesh adaptation for 3D anisotropic diffusion problems with application to fractured reservoir simulation

Li、Huang · 30 页 · [原文入口](https://arxiv.org/pdf/1509.06604)

**重点页**　5–8 度量，8–15 试验与储层，16–23 后续分析。

将扩散张量与误差度量比较，目标各向异性和离散最大值原理可能提出不同要求。　**对应专题**　[13](./13-metric.md)、[17](./17-fem.md)

<a id="p12"></a>

### P12　Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates

Jonathan R. Shewchuk · 59 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf)

**重点页**　7–30 展开，31–49 自适应谓词，50–57 实验与限制。

使用误差界决定精度升级，注意舍入环境与运算次序。不能自动保证后续点构造精确。　**对应专题**　[02](./02-predicates.md)

<a id="p13"></a>

### P13　Tetrahedral Mesh Generation by Delaunay Refinement

Jonathan R. Shewchuk · 10 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/delref3d.pdf)

**重点页**　2–6 低维保护，7–10 距离分析。

三维段、片、体的插入触发链与二维不同，半径边长比不能消除薄片。　**对应专题**　[08](./08-refinement-3d.md)

<a id="p14"></a>

### P14　Delaunay Refinement Algorithms for Triangular Mesh Generation

Jonathan R. Shewchuk · 58 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/2dj.pdf)

**重点页**　10–20 Ruppert，21–31 Chew，37–56 小角和实现。

比较插入半径下界与小角保护，关注哪些结论取决于输入角条件。　**对应专题**　[04](./04-planar-cdt.md)、[05](./05-refinement-2d.md)

<a id="p15"></a>

### P15　What Is a Good Linear Finite Element? Interpolation, Conditioning, Anisotropy, and Quality Measures

Jonathan R. Shewchuk · 70 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/elemj.pdf)

**重点页**　5–34 插值与各向异性，34–63 谱与度量。

长篇预印本。函数值、梯度和矩阵谱的误差放大机理不同，需明确优化目标。　**对应专题**　[17](./17-fem.md)

<a id="p16"></a>

### P16　Aggressive Tetrahedral Mesh Improvement

Klingner、Shewchuk · 18 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/aggress.pdf)

**重点页**　5–8 操作和图割，9–16 调度与结果。

局部形状改善要联合点移动、拓扑更改、增加与移除顶点。关注质量分布尾部。　**对应专题**　[09](./09-quality-flips.md)、[20](./20-adapt-merge.md)

<a id="p17"></a>

### P17　Constrained Delaunay Tetrahedralizations and Provably Good Boundary Recovery

Jonathan R. Shewchuk · 12 页 · [原文入口](https://people.eecs.berkeley.edu/~jrs/papers/cdtbasic.pdf)

**重点页**　3–7 棱保护，8–11 约束插入和退化。

为什么要保护低维段，以及为什么使用 CDT 可能减少新增点。　**对应专题**　[06](./06-plc.md)、[07](./07-recovery.md)

<a id="p18"></a>

### P18　Constrained Delaunay Tetrahedrization: A Robust and Practical Approach

Diazzi、Panozzo、Vaxman、Attene · 15 页 · [原文入口](https://arxiv.org/pdf/2309.09805)

**重点页**　4–9 鲁棒 CDT，10–13 局限，14–15 过滤与候选验证。

隐式 Steiner 点、半腔扩张失败和备用包裹法。输出舍入需重新验证。　**对应专题**　[02](./02-predicates.md)、[07](./07-recovery.md)
