# LayerHER 项目交付说明

本次交付包含研究代码、效果图和离线三维演示。建议先看 README.md，再下载整个项目并解压。查看已有结果无需安装 Python。

## 验收清单

| 内容 | 入口 | 检查方法 |
|---|---|---|
| 候选结构 | [三维查看器](results/viewer.html) | 本地用浏览器打开，切换 C01 至 C12，旋转并缩放晶胞 |
| 训练和筛选 | [损失曲线](results/loss_curve.png) · [HER 初筛](results/her_performance.png) | 检查训练趋势与候选排序，初筛值为插值估计 |
| 分组验证 | [验证图](results/validation.png) | 检查不同预测目标的误差 |
| 方向实验 | [方向比较](results/rot_graph.png) | 分别查看方向差和绝对能量误差 |
| 迁移演示 | [离线动画](results/migration.html) · [受力图](results/path_forces.png) | 对照采样帧与路径受力，注意未收敛点 |

## 代码与复现范围

- prepare.py、core.py、run.py 负责数据准备、图模型、训练与采样。按 [README](README.md) 从头运行，检查生成的 model.pt 及 results/C01.cif 至 C12.cif。
- view3d.py 从候选 CIF 生成三维预览。validate.py 按组成分组进行五折验证。
- star_test.py、neb_model.py、path_forces.py 分别用于方向建模、受限路径建模和受力检查。周期性电子结构计算另需 requirements-dft.txt 中的依赖。
- 公开包不含训练数据、预训练权重、逐点计算记录和中间缓存。高级分析脚本依赖相应上游计算，不能仅凭效果图复算。README 的命令覆盖基础生成和验证，不覆盖完整 DFT 实验。
- 数据版本、文献参照、AI 辅助说明与许可范围见 [SOURCES.md](SOURCES.md)。
