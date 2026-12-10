# C4/C5 水平脊髓横断参考

该模型基于 Spine Generic Public Database 的 `sub-sherbrooke01`。同一次 T2* MRI 采集提供人工灰质分割、人工校正的脊髓整体分割和椎间盘定位标签。项目使用椎间盘标签 5 所在的轴向切片。标签 5 对应 C4 与 C5 椎间盘，切面高度按本项目图谱的 `JT-003` 对齐。[原始数据及许可证](https://github.com/spine-generic/data-multi-subject/tree/a0738046538232df8e09eba8d98899eada9c11d5) · [数据论文](https://doi.org/10.1038/s41597-021-00941-8) · [椎间盘标签定义](https://spinalcordtoolbox.com/7.2/user_section/command-line/sct_label_vertebrae.html)

灰质轮廓来自手工分割。白质轮廓为脊髓整体减去灰质。四个角沿灰质轮廓分区，分界是近似标示。中央管依据灰质联合定位，显示直径和纵向长度由可视化设置决定。此颈段切面没有胸段形态的侧角。[脊髓组织学参考](https://histology.oit.duke.edu/MBS/SysSci/SS-CNS/SS-CNS.html)

源体素间距为 0.5 × 0.5 × 5 毫米。建模时将同一切面的轮廓等比缩放，并以本项目 HRA 脊髓局部中心对位。模型用 1.6 毫米厚度提供可旋转的切面显示。该厚度不代表 MRI 纵向分辨率或其他脊髓节段。默认从人体下方观察，画面上方为前，画面左方为人体右侧。

使用 `python -B scripts/build_spinal_cord_section.py` 可从本目录中的源分割重建资产。依赖 NumPy、NiBabel、scikit-image、Shapely 2.1 或更新版和 mapbox-earcut。生成清单记录源文件校验值、配准锚点、各模型命名及形态来源。

数据和衍生切面使用 CC BY 4.0。请署名 Spine Generic Public Database (Multi-Subject), Cohen-Adad et al. [许可证](https://github.com/spine-generic/data-multi-subject/blob/a0738046538232df8e09eba8d98899eada9c11d5/LICENSE)
