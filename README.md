# LayerHER

二维 Mo–W–S–Se 合金的图条件扩散生成与氢吸附筛选

[数据来源与使用范围](SOURCES.md) · [三维结构](results/viewer.html) · [氢迁移演示](results/migration.html)

![候选结构](results/generated_structures.png)

模型在固定 MX₂ 拓扑下学习晶格常数和半层厚。程序枚举 21 种组成，每种采样 64 次，再生成具体占位。初筛使用四个二元材料的边缘吸附参考值插值，不能据此确认合金的实际催化活性。

## 如何复现生成过程

在 Windows CPU 环境中使用 Python 3.14 虚拟环境。下载 [JARVIS 2D 数据](https://ndownloader.figshare.com/files/38521268)，保存为仓库上一级的 j.zip，无需解压。在项目副本根目录执行以下命令，重新运行会覆盖同名图片。

```powershell
python -m pip install -r requirements.txt
python prepare.py ../j.zip
python run.py
python view3d.py
python validate.py
```

首次训练会生成 `model.pt`。之后可用 `python run.py --sample` 重新采样。上述命令覆盖结构生成和五折验证。周期性电子结构计算还需安装 `requirements-dft.txt` 中的依赖，并重新生成仓库未附带的中间计算结果。

## 方向信息能改善哪些预测？

![方向模型对比](results/rot_graph.png)

在两个留出母体的四个方向差测试中，加入角度信息后，能量差 MAE 从 0.295 降至 0.175 eV。无角度模型按构造无法区分这些方向。在另一组绝对能量测试中，MAE 从 0.143 升至 0.215 eV。现有样本仅支持局部改善的初步判断。

## C07 氢迁移路径复核

![氢迁移演示](results/migration.gif)

15 帧采样中，12 个普通中间点有 8 个未通过垂直力检查。动画展示采样路径，尚不能据此报告收敛的最小能量路径或迁移能垒。

![逐帧受力](results/path_forces.png)
