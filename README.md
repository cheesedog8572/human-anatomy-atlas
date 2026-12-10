# 三维人体解剖图谱

[在线试用](https://cheesedog8572.github.io/human-anatomy-atlas/) · [下载离线版](https://github.com/cheesedog8572/human-anatomy-atlas/releases/latest)

这是一个可搜索、可逐层查看、可点选内部结构的三维人体图谱。主图有 1,446 个可定位目录项，其中包含局部对位和建模参考。

## 评审体验

- 在「骨骼」搜索「尺骨」或「锤骨」，观察镜头聚焦和周围组织半透明的效果。
- 在「器官」搜索「胃皱襞」或「房间隔」，直接在三维画布点选内部结构。
- 搜索「脊髓」，切换 C5 和 S5，比较灰白质切面与尾端外轮廓。

桌面 Chrome 或 Edge 可直接试用。离线版下载并解压后，打开 `full-atlas.html` 即可。结构来源与适用范围显示在应用详情中，也可查看[器官内部结构复核表](reference/anatomy/organ-interior-review.md)。

## 数据许可

数据来源与授权按各模型资产清单记录，包括 BodyParts3D、Human Reference Atlas、Z-Anatomy、SPARC 和 PAM50。改编的数据保留来源要求的署名与同方式共享条款。请按各来源实际许可使用相应资产。

## 项目说明

全身图谱支持骨骼、肌肉、关节与结缔组织、区域皮肤、血管和器官与组织，可自选叠加层。206 块骨骼均可单独搜索和点选。左右锤骨、砧骨和镫骨各自保留原始网格，每侧三块共同对齐同侧颞骨。主图颞骨未细分鼓室，六块听小骨标为局部对位参考。选中后可用「单独显示」查看。[听小骨与尾骨对位记录](reference/anatomy/skeleton-z-registration.json)

肌肉目录有 438 项，当前 432 项可定位。新增接入 BodyParts3D 3.0 的双侧颈棘肌、多裂肌、腹直肌、腹内斜肌、腹横肌、腰方肌和背阔肌。另有双侧第 11 肋间隙肋间外肌和左掌短肌的独立源模型，这三项仍待主图对位。双侧第 1 肋间隙肋间内肌和右掌短肌缺少可验证的独立网格。[新增肌肉配准记录](reference/anatomy/muscle-bp3d3-recovery.json) · [肋间肌原位模型](public/anatomy/muscles/native-references/z-anatomy-external-intercostal-11.glb) · [左掌短肌源模型](public/anatomy/muscles/native-references/palmaris-brevis/physiome-left-palmaris-brevis.glb)

关节与结缔组织有 140／144 项可定位。其中 4 项只展示已经核验的子束，包括双侧腕掌侧桡腕韧带的桡舟头、桡头韧带，以及双侧三角韧带的胫跟、后胫距韧带。前纵韧带、后纵韧带和棘上韧带均接入源网格，并按椎骨附着位置逐段核对。双侧髌韧带和踝关节囊仍待补。[关节资产清单](public/anatomy/joints/manifest.json) · [附着复核](reference/anatomy/joint-source-map.json)

血管目录包含 B 机交接清单的 113 项血管（72 项动脉、41 项静脉），当前均已有可定位网格。新增左右腓动脉的源主干，以及左右颈外动脉经核验的近、中段。颈外动脉与主图既有颈总动脉来自不同来源，连续分叉仍待验证。其他血管保留各自的来源范围，右肱静脉条目目前显示内侧部分。[血管资产清单](public/anatomy/arteries/manifest.json) · [四项血管复核](reference/anatomy/z-artery-registration.json)

在「器官」中点击器官名称进入内部结构。大脑可浏览深部核团、脑室、内囊和白质，双肺默认显示肺内支气管树，双肾显示皮质和髓质。胃可切换餐后 MRI 胃腔、低充盈胃皱襞、幽门与胃内壁以及胃壁四层。胃皱襞和周围黏膜可分别在模型上点选。包含表面分区的器官另有「外形分区」切换。配准待核与原位参考可以从对应器官内部目录单独打开，详情标明来源和适用范围。[器官接入记录](reference/anatomy/organ-detail-intake.json)

器官复核版补入四个独立心腔、右心室乳头肌、双肺肺内动静脉、双肾的肾盂和肾盏等源网格。在心脏的「房间隔」可查看解剖建模参考，并分别点选卵圆窝底、前下方肌性支柱和周围折缘。进入脊髓后可在 PAM50 拉直模板的 C1 至 S5 节段连续移动切面并点选灰质、白质。源数据每 0.5 mm 采样，切面显示支持插值。945 个切面中 905 个具备灰白质，尾端约 20 mm 显示有资料的外轮廓。可另外查看标注为概率的左右皮质脊髓侧束和后索。原始颈段 C4/C5 单人 MRI 切面留在「独立切片」供对照。 [54 个器官入口复核结果](reference/anatomy/organ-interior-review.md)

21 个皮肤区域共用同一外皮，保留源网格的全部三角面。发际、腋窝和腹股沟等边界依据骨骼与外形近似划分。[分区与边界校验](public/anatomy/skin/manifest.json)

## 本地运行

```powershell
npm install
npm run dev
```

打开终端显示的本地地址。在「叠加」模式勾选骨骼和关节，搜索「右前臂骨间膜」。选中后，镜头会聚焦，目标呈金色高亮，周围结构变为半透明。「取消选中」恢复组织配色。「单独显示」可隐藏其余结构。

默认配色接近人体组织，整肺与各肺段共用同一种肺组织色。参考 [NLM 人体彩色切片](https://www.nlm.nih.gov/research/visible/photos.html)。

点击「血管」可按名称、部位或任务编号查找血管，并查看条目是否有可定位网格。在「叠加」模式勾选「血管」和「骨骼」，可观察血管和骨骼的相对位置。点「器官」进入器官与组织目录。点开心脏等器官可查看细部，再点「返回器官整体」恢复外形。也可在「叠加」中勾选「器官」。

从「器官 → 胸腹与盆底」打开左右肺，默认可查看支气管树，也可逐支点选。「外形分区」可查看右肺十段、左肺八段，也可按段名或 RE-035 至 RE-052 搜索。左肺尖后段和前内侧底段各合并两个源段。两侧支气管与肺外形使用同一个 HRA 源模型和相同的定位校正。[支气管对位记录](reference/anatomy/organ-hra-lung-airways-registration.json)

从「器官」进入「女性参考」，可独立浏览 HRA 原位资料。左右输卵管的峡部和壶腹内腔面可以分开点选，宫颈管内腔面保留 HRA 源曲面。卵巢整体、子宫分区、阴道表面、卵泡建模和脊髓分段都注明了来源范围。[女性参考资产](public/anatomy/female-reference/manifest.json)

从「器官 → 交付预览」可按系统、名称或编号查看仍需独立核对的 B 机 v22 交付。已经补到主图的编号可直接在器官细部查找。LY-011、LY-012 共用一份双侧肺内淋巴结参考。左右初级视觉皮层带和语言网络复合模型可在大脑的「外形分区」独立查看。[v22 接入记录](reference/anatomy/b-v22-intake-summary.json)

男性主图和女性参考均可在「背部 → 中枢神经系统」打开脊髓。主图使用 HRA 男性脊髓，按 BodyParts3D 椎管对位，供查看与椎骨的相对位置。女性参考使用 HRA 女性体模的原位模型。[主图脊髓对位记录](reference/anatomy/hra-male-spinal-cord-registration.json)

点画布右下角的「剖切」，可沿横断、冠状或矢状方向调整深度，或翻转保留的一侧。切面作用于当前可见图层。「重置视图」退出剖切。

开启皮肤叠加时，完整体表会遮住内部结构。锁定结构或移动切面后，查看器在参考外皮的范围内显示内部结构。独立图层保留各源模型的原始网格。

## 资产与校验

[骨骼资产](public/anatomy/skeleton/manifest.json)、[骨骼补充资产](public/anatomy/skeleton-supplement/manifest.json)、[肌肉资产](public/anatomy/muscles/manifest.json)及[关节与结缔组织资产](public/anatomy/joints/manifest.json)记录逐项来源、坐标和覆盖率。每个工作编号对应同一场景中的一个可选对象。原坐标、局部对位、整组源网格中分出的结构均保留来源证据。

```powershell
npm run check:assets
npm run build
```

下载官方网格归档、IS-A 网格映射表和 Z-Anatomy 的 `MuscularSystem100.fbx`，可在单独的目录重建肌肉 GLB。Z-Anatomy 重建脚本用发布清单校验输出的字节数与哈希。

```powershell
py scripts/build_muscles.py isa_BP3D_4.0_obj_99.zip partof_BP3D_4.0_obj_99.zip --isa-elements isa_element_parts.txt --output build/muscle-rebuild
py scripts/build_muscle_bp3d3.py BodyParts3D_3.0_obj_99.zip --output build/muscle-rebuild
node scripts/build_z_anatomy_supplement.mjs MuscularSystem100.fbx build/muscle-rebuild
```

## 导出离线页面

```powershell
npm run export:html
```

用支持 WebGL 2 的浏览器打开 `dist/full-atlas.html`。页面内嵌图层和参考模型，可离线浏览。可用 `npm run export:html -- <输出路径>` 指定文件位置。

## 数据来源

BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International.

使用官方 BodyParts3D 4.0 成人男性参考模型的减面网格。模型采用坐标转换 `(x, y, z) → (x, z, −y) × 0.001`，单位为米，`+X` 向人体左侧，`+Y` 向上，`+Z` 向前。 [官方下载](https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html) · [官方许可](https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html)

BodyParts3D 3.0 补充网格按照旧版归档的 CC BY-SA 2.1 Japan 发布。局部配准的训练骨骼、验证骨骼及误差见[颅面配准](reference/anatomy/muscle-bp3d3-face.json)、[足部配准](reference/anatomy/muscle-bp3d3-foot.json)与[肋间隙配准](reference/anatomy/muscle-bp3d3-ribs.json)。 [旧版官方档案](https://dbarchive.biosciencedbc.jp/data/bodyparts3d/20110915/) · [旧版许可](https://creativecommons.org/licenses/by-sa/2.1/jp/deed.en)

Z-Anatomy 补充网格按 CC BY-SA 4.0 发布。双重署名、原始 FBX 名称与[局部配准记录](reference/anatomy/z-anatomy-registration.json)随包保留。 [Z-Anatomy 官方模型许可](https://github.com/Z-Anatomy/Models-of-human-anatomy/blob/master/License.txt)

中文词条参考全国科学技术名词审定委员会公布的《人体解剖学名词》。 [第二版《人体解剖学名词》](https://www.cnterm.cn/sd/yxjk/sdml/202311/t20231128_761326.html)
