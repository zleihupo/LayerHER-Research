# 数据来源与使用说明

本项目是一项研究练习，使用 OpenAI Codex 辅助编写代码、整理文档和分析结果。模型沿用已有的图消息传递和去噪扩散思路。项目的具体工作包括约束晶胞参数、生成占位、构造硫空位模型及比较氢吸附自由能。未做晶体结构新颖性检索。

## 方法与参照项目

- Ho、Jain 与 Abbeel，[Denoising Diffusion Probabilistic Models](https://arxiv.org/abs/2006.11239)。本项目在两个标准化几何量上扩散。
- [deamean/material_generation](https://github.com/deamean/material_generation/tree/7a25fb1a0eb92c8bcc969411d47f1d743b76ac8f) 作为任务与功能对照。没有在相同数据上复现实验。文中岭回归是本地实现的对照。
- PyTorch 用于训练，ASE 用于构建结构、读写 CIF 和热化学参考，PySCF 用于周期性电子结构计算。数值计算和绘图使用 NumPy、SciPy 及 Matplotlib。依赖由用户独立安装。

## 输入与派生结果

- Choudhary 等，[JARVIS](https://doi.org/10.1038/s41524-020-00440-1)，[数据索引](https://github.com/usnistgov/jarvis/blob/master/jarvis/db/figshare.py)。使用 dft_2d、文件 38521268，内部文件 d2-12-12-2022.json。原始 ZIP 的 SHA-256 为 eb38d5d16c15e8b9afeef964a47dd6434d2770fc601c21eab35b354ac2b06914。prepare.py 提取特征，core.py 合并同组成同晶相记录。训练权重和四个二元参考结构依赖该来源。
- [Insights into Hydrogen Evolution Reaction on 2D Transition Metal Dichalcogenides](https://www.cambridge.org/engage/chemrxiv/article-details/60c75942469df462c6f45821)，表 1。run.py 用四个边缘吸附参考值构造线性插值，不能替代单独的位点计算。
- Y. Li 等，[RSC Advances 13, 34464–34474 (2023)](https://doi.org/10.1039/D3RA07065D)，[CC BY-NC 3.0](https://creativecommons.org/licenses/by-nc/3.0/)。run.py 使用一条报道配比换算的 W 和 Se 分数 0.18、0.86 作为距离参照。未附论文插图、图 2 转录表或对应回归模型。
- [NIST 氢气数据](https://webbook.nist.gov/cgi/cbook.cgi?ID=C1333740&Mask=1000)及 [ASE 热化学文档](https://docs.ase-lib.org/_modules/ase/thermochemistry.html)用于热化学校核。计算设定见实验记录。
- 仓库中的三维预览和离线查看器由 view3d.py 从候选 CIF 生成。图中的平铺不增加独立样本数量。

## 使用范围

当前版本未授予统一开源许可。请分别核对数据、文献、软件和派生文件的适用条款。此处的引用不代表原作者认可本项目或授权所有用途。

数据集的版本引用为 Kamal Choudhary, [JARVIS-DFT 2D dataset, v8](https://doi.org/10.6084/m9.figshare.6815705.v8)。本地 ZIP 的 MD5 与 Figshare 编号 38521268 一致。Figshare API 返回的许可字段为空，[DataCite v8 登记记录](https://api.datacite.org/dois/10.6084/m9.figshare.6815705.v8) 的 rightsList 标明 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。本项目对原始数据做了子集筛选、坐标换算和去重，并据此训练模型。该许可说明仅针对来源数据。

## 相关工作与项目范围

[PhysiLearn/SCDM](https://github.com/PhysiLearn/SCDM) 已探索对称性约束下的二维晶体扩散生成。[Mehta 等（2026）](https://doi.org/10.1016/j.jpcs.2026.113518) 已研究多相 MoWSSe 的析氢活性。本项目在固定 MX₂ 拓扑下对晶格常数和半层厚进行采样，再对有限的空位位点做固定基底计算。上述文献是相关工作，不能作为本项目具体占位、吸附自由能或实验活性的验证。
