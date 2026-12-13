# 0.1.0 实现来源记录

本版算法和文件解析代码在本工作区以 Rust 编写，仅使用标准库和本地模块。没有复制或翻译 TetGen 源代码，没有绑定其他网格生成器，没有使用外部构建脚本或第三方测试库。Apache-2.0 许可文本使用已有的标准许可证副本。

早期研究查阅过第三方 Rust 项目的接口、说明和部分代码。起初的空脚手架曾试编译 spade 和 robust。确定纯自研要求后移除了两者，清理构建产物并重新生成锁文件，再编写算法实现。本记录不主张开发者从未接触任何第三方项目。测试中的小几何案例自行构造。工作区外的 fTetWild 样本只用于本地读入验证。

核验方式为检查 Cargo.lock 和 cargo metadata --offline --locked。所有包应位于 crates 目录，source 字段均为空。许可证声明不构成专利审查或工业可靠性认证。

## 0.2.0

新增的 6 个 crate 和混合细化、文件解析、命令行均使用 Rust 标准库与工作区内代码。未引入第三方依赖。examples/generated 中的样例由本程序从仓库内的坐标或规则尺寸生成，未包含外部网格。

## 0.3.0

新增的约束恢复、奇偶域提取、尺寸场与 OBJ 解析使用本地 Rust 模块。没有查阅或引入 TetGen 源码。box、concave、cavity、facing 为本项目构造的坐标样例，生成结果不依赖第三方模型。
 
## SolidCore 集成首轮

CAD 端使用独立 Cargo 工作区，调用上游 solidcore-step、solidcore-ops、solidcore-tess，保留源面编号。spade 由上游引入。第三方通知、依赖树和样例说明见 [CAD 目录](../../integrations/solidcore/README.md)。主工作区新增 MSH 2.2 的原始标签与物理组模型，没有新增外部依赖。
