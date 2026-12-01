# KaryoTrace 使用教程

KaryoTrace（命令名 `KT`）用多个现代基因组重建祖先染色体，也能把新物种的基因投射到已有祖先核型。本文以 **KT 1.7.0** 和毛茛目为例。两条路线都使用核心集绘制核型图、共线性点图和拓扑图，最后在甘肃耧斗菜上绘制稳定基因对。

| 你手上有什么？ | 从哪里开始？ |
| --- | --- |
| 一套可用的 KT 祖先数据库，以及待分析物种的 GFF3 和蛋白序列 | [路线一：从投射到稳定基因对](#with-db) |
| 参考物种的 GFF3 和蛋白序列，需要自己重建祖先核型 | [路线二：从祖先重建到稳定基因对](#from-genomes) |

### 先认识几个概念

| 名称 | 在分析中代表什么 |
| --- | --- |
| **参考物种、目标物种** | 参考物种共同提供重建祖先核型的证据。目标物种是希望投射到该核型并作图的基因组。两份清单可以有重叠。 |
| **CAR 和祖先位点** | CAR 是重建得到的一条祖先染色体，如 `CAR2`。每个祖先位点有唯一 ID、所属 CAR 和在 CAR 上的排序。祖先坐标表示位点顺序，现代基因坐标用 bp。 |
| **OG、HOG 和拷贝** | OG 是直系同源群。HOG（层级直系同源群）是在指定物种树节点上源于同一祖先基因的一组后代基因。一个家族可以解析出多个祖先位点，一个祖先位点在某个现代物种中也可对应多个基因。跨物种对照时保留 KT 的完整位点 ID。 |
| **核心集与扩展集** | 核心集（`backbone`）保留通过多物种证据筛选的骨架位点。扩展集（`enriched`）纳入后续富集的位点，通常覆盖更多基因。两个集合分别排序。 |
| **相对倍性** | 配置中的 `ploidy` 是以目标祖先为参照、由共线性深度等证据支持的物种拷贝数上限。例如预期一个祖先区段在两个物种中分别对应两段和四段，可分别填 `2`、`4`。相同的 `2:2` 比值本身不能确定上限该取 1 还是 2，还要结合祖先节点与重复事件。 |

### 运行前准备

以下命令在 Linux 的 Bash 中运行。先确认 `KT --version` 显示 `KT 1.7.0`。如果已经配置好运行环境，可直接准备物种清单。

<details>
<summary>首次使用：准备 KT、OrthoFinder 和绘图环境</summary>

以下示例假定已取得 `KaryoTrace-v1.7.0-linux-x86_64.tar.gz`，在压缩包所在目录执行。主环境运行 KT 重建和 R 绘图。OrthoFinder 3 用于建库及新物种投射，EGT 环境用于最后三个分析。

```bash
# 解压 Linux x86_64 发布包，记录其中环境文件和可执行程序的位置。
tar -xzf KaryoTrace-v1.7.0-linux-x86_64.tar.gz
kt_pkg="$(pwd)/KaryoTrace-v1.7.0"

# 根据发布包的环境文件安装重建和绘图依赖，其中包含 OrthoFinder 2.5.5。
conda env create -f "$kt_pkg/environment.yml"
# -f 指定发布包的环境定义；其中的环境名为 karyotrace。

# 为建库和投射单独安装 OrthoFinder 3 及其比对、建树工具。
conda create -n kt-of3 -c conda-forge -c bioconda orthofinder=3.2 diamond famsa fasttree aster
# -n 指定环境名；-c 指定软件源；aster 提供 astral-pro。

# 给拓扑分析单独安装发布版验证过的 EGT 和数值、绘图库。
conda create -n kt-egt -c conda-forge python=3.12 pip
conda run -n kt-egt python -m pip install -r "$kt_pkg/requirements-egt.txt"
# conda run -n 在指定环境执行命令；-r 读取固定版本的依赖清单。

# 激活主环境，让 KT 找到二进制程序以及另两个环境的正确入口。
conda activate karyotrace
export PATH="$kt_pkg/target/release:$PATH"
export KT_ORTHOFINDER="$(conda run -n kt-of3 which orthofinder)"
export KT_EGT_PYTHON="$(conda run -n kt-egt python -c 'import sys; print(sys.executable)')"

# 初始化 ETE 的 NCBI 分类数据库，用来解析物种名、类群和系统发育权重。
"$KT_EGT_PYTHON" -c 'from ete4 import NCBITaxa; NCBITaxa()'
# -c 执行引号内的 Python 代码。首次建立本地分类库需要联网。

# 确认实际调用的 KT 版本；任意模块可用 --help 查询选项。
KT --version
```

重新打开终端后，激活主环境并恢复上述路径变量。`hmmbuild` 和 `hmmsearch` 应能在主环境直接调用。路线二的 `akr` 命令会单独选用主环境的 OrthoFinder 2.5.5。

</details>

**两条路线使用同一种样本清单格式。** 每个物种一行，字段间用真正的 **Tab** 分隔；相对路径从清单所在目录解析。下例可直接作为 `targets.conf` 的模板，文件名按自己的数据修改。五个目标物种中有三个毛茛科和两个其他科，可以跑完本教程的全部分析。

```tsv
species	gff	protein	ploidy	fai
Aquilegia_kansuensis	data/Aquilegia_kansuensis/genes.gff3	data/Aquilegia_kansuensis/proteins.fa	2	data/Aquilegia_kansuensis/genome.fa.fai
Aquilegia_vulgaris	data/Aquilegia_vulgaris/genes.gff3	data/Aquilegia_vulgaris/proteins.fa	2	data/Aquilegia_vulgaris/genome.fa.fai
Coptis_chinensis	data/Coptis_chinensis/genes.gff3	data/Coptis_chinensis/proteins.fa	2	data/Coptis_chinensis/genome.fa.fai
Berberis_thunbergii	data/Berberis_thunbergii/genes.gff3	data/Berberis_thunbergii/proteins.fa	2	data/Berberis_thunbergii/genome.fa.fai
Papaver_rhoeas	data/Papaver_rhoeas/genes.gff3	data/Papaver_rhoeas/proteins.fa	2	data/Papaver_rhoeas/genome.fa.fai
```

- **`species`** 使用唯一的字母、数字或下划线名称，如 `Aquilegia_kansuensis`。拓扑模块会把下划线换成空格并查询 NCBI 分类库。如果用组装代号，可给三个拓扑模块传 `--taxa aliases.tsv`，表头为 `Species` 和 `TaxID`，用 Tab 分隔。
- **`gff`、`protein`** 使用同一版注释的 GFF3 和蛋白 FASTA。每个物种选一个代表单倍型，保留核染色体及其对应注释和蛋白，先去除未挂载 scaffold。KT 通过 GFF3 的基因、转录本和 CDS 标识关联蛋白；同一基因有多个可匹配蛋白时，保留最长的一个。
- **`ploidy`** 填正整数。换数据时按自己的祖先节点和共线性证据填写。
- **`fai`** 推荐提供来自同一组装的 FASTA 索引，染色体名须与 GFF3 一致。可用 `samtools faidx data/Aquilegia_kansuensis/genome.fa` 生成示例中的 `.fai`。省略第五列时，KT 优先采用 GFF3 的 `##sequence-region`，缺失时用末端注释坐标估计长度；绘制整条染色体时应优先使用真实长度。

下面从**保存清单的工作目录**执行命令。示例中的 `ag/`、`data/` 和输出目录均相对于这个目录。首次分析请为重建、建库、投射及三个拓扑分析分别选择新的输出目录。每次运行的日志路径会显示在终端，详细日志在 `KT_logs/`。

<a id="with-db"></a>

## 路线一：已有祖先核型库，从 KT project 开始

### 1. 将目标物种投射到核心集

这里的“库”指 `KT makeag` 生成的**完整数据库目录**。双库包含 `backbone/`、`enriched/` 和 `shared/`。例如 `ag/ranunculales/backbone/` 中有 `reference.ag`（位点、CAR、供体基因与坐标）和 `reference.hmm`（蛋白搜索模型）。复制数据库时保留整套目录及符号链接。若手中只有一个 `.ag` 文件，请先向提供者取得同一版配套库，后面的自动投射还要读取 HMM 和供体证据。

若收到的是单集库，可将下文的 `ag_dir` 直接指向含 `karyotype.txt` 的目录。文件内容为 `backbone` 时原样使用示例；若只有 `enriched`，则在投射、核型图、点图以及 MLT、MGT、stable 命令中统一指定 `--karyotype enriched`，结果对应扩展集。

```bash
# 设置已有数据库和本次投射目录。
ag_dir=ag/ranunculales
proj_dir=results/with-db/project

# 搜索目标蛋白，结合直系同源和共线性证据，将现代基因分配到祖先位点。
KT project -c targets.conf --database "$ag_dir" --karyotype backbone -o "$proj_dir" -t 16
# -c 是目标物种清单；--database 是已有数据库目录。
# --karyotype backbone 明确使用核心集。project 直接读取双库根目录时默认选 enriched。
# -o 是新建的投射目录；-t 是线程数，请按机器资源调整。
```

先打开 `$proj_dir/modern/Aquilegia_kansuensis.tsv`。一行对应一个已分配现代基因，`GeneName`、`ChrName`、`Start`、`Stop` 给出其身份和位置，`Orthogroup` 保存 KT 祖先位点 ID，`AncestorCAR` 是该位点所属的 CAR。自动投射的分类和邻域冲突统计见 `$proj_dir/of_projection/summary.tsv`。单个物种也可以完成投射和下一步的两种图。

### 2. 绘制核型图和共线性点图

```bash
# 将祖先和各目标物种的染色体按 CAR 着色。
KT karplot -c targets.conf -o "$proj_dir" --karyotype backbone
# -c 选择要画的物种；-o 指向上一步已完成的投射目录；--karyotype 须与投射层级一致。

# 绘制每个目标物种与祖先之间的共线性点图。
KT dotplot -c targets.conf -o "$proj_dir" --karyotype backbone --limit-length 10
# -c、-o、--karyotype 与上面相同；--limit-length 10 要求至少 10 个连续同 CAR 的已映射基因形成区段种子。
```

- **核型图**在 `$proj_dir/karplot/`，先看 `Ancestor.pdf` 的 CAR 配色，再看 `Aquilegia_kansuensis.pdf` 的现代染色体。如果投射表包含区域复核字段 `BlockCAR`，现代核型图用它着色，否则使用 `AncestorCAR`。
- **点图**在 `$proj_dir/dotplot_wgdi10/Aquilegia_kansuensis.pdf`，包含按位点顺序和按坐标展示的两个面板。一个点连接一个祖先位点与一个现代基因；连续正、反斜线均可表示保留的共线性。想查看所有映射点，可将 `--limit-length` 改为 `1`，另存到 `dotplot_wgdi1/`。这个参数只影响点图。

### 3. 绘制 MLT 和 MGT 拓扑图

两者共用同一份证据：对每个现代基因组，统计两个核心位点落在同一条染色体时的物理距离。某位点在该基因组缺失或有多个不同的候选拷贝时，该基因组不提供涉及该位点的距离。其他基因组能唯一定位的拷贝仍参与分析。

```bash
# 将在毛茛目基因组中具有相似距离格局的祖先位点投影到二维平面。
KT mlt --database "$ag_dir" --project "$proj_dir" --clade Ranunculales -o results/with-db/mlt
# --database 读取同一核心库；--project 提供现代基因坐标；--clade 选择参与加权的类群；-o 指定新的 MLT 目录。

# 按全基因组的位点对距离比较本次投射的全部物种。
KT mgt --database "$ag_dir" --project "$proj_dir" -o results/with-db/mgt
# --database 和 --project 与 MLT 相同；-o 指定新的 MGT 目录。
```

| 打开哪个文件 | 图中一个点代表什么 | 怎么读 |
| --- | --- | --- |
| `results/with-db/mlt/mlt.html` | 一个祖先位点，按 CAR 着色 | 观察哪些位点在所选物种中保留相似的距离格局。`mlt.df` 保存坐标，`mlt.npz` 保存按系统发育权重汇总的位点矩阵。 |
| `results/with-db/mgt/mgt.html` | 一个基因组 | 彼此靠近的点在本次分析中具有相似的基因排列格局。坐标见 `mgt.df`；结合 `samples.tsv` 的 `Unique`、`Ambiguous`、`Missing` 评估各物种的可用证据。 |

MLT 的所选类群至少要包含 2 个样本，且需至少 4 个祖先位点；MGT 至少需要 4 个基因组。UMAP 默认种子为 42，邻居数取 30 与“点数减一”中的较小值，因此本例的五物种 MGT 使用 4 个邻居。UMAP 坐标轴没有物理单位，物种分化时间需由独立的系统发育分析估计。多倍体可能只有少量位点能唯一定位；此时 MGT 中的位置可能受缺失模式影响。三个拓扑模块默认取核心集，兄弟输出目录会复用同一份 `.kt-egt/` 缓存。位点对数量随位点数平方增长；空间紧张时，可为三个模块指定同一个 `--cache /path/to/cache`。显式传入 `--project` 会分析投射样本，省略时则分析库中的参考物种。

### 4. 识别稳定基因对，并在甘肃耧斗菜上画图

```bash
# 比较毛茛科与其余目标物种的位点间距变异，在甘肃耧斗菜染色体上画弧线。
KT stable --database "$ag_dir" --project "$proj_dir" \
  --clade Ranunculaceae --reference Aquilegia_kansuensis -o results/with-db/stable
# --clade 定义内群，投射清单中的其余样本构成外群，两组各至少需要 2 个基因组。
# --reference 必须与清单中的样本名完全相同，决定弧线画在哪个基因组上。
# --database、--project 与上一步相同；-o 指定新的稳定对结果目录。
```

本例中内群是三个毛茛科物种，外群是同属毛茛目的日本小檗和虞美人。EGT 默认要求内群观测比例至少 50%，并用两组距离标准差的对数比衡量稳定性；标准化得分低于 −2 的位点对标记为 `stable_in_clade`。

- `classification/unique_pairs.tsv` 包含各类标记，筛选 **`stable_in_clade == 1`** 得到统计稳定对；`classification/summary_stats.tsv` 给出内外群样本数和各类别总数。
- `stable-all.pdf` 展示两端均可在参考基因组唯一定位、且位于同一染色体不同坐标的所有稳定对。`stable-representative.pdf` 每条染色体最多画 30 条代表弧线，下方两轨为各 CAR 的窗口位点数和比例。因此“统计稳定对”“可画的稳定对”“代表弧线”是三个不同的计数。上述文件均在 `results/with-db/stable/` 下。

<a id="from-genomes"></a>

## 路线二：没有祖先核型库，从 KT akr 开始

### 1. 选参考物种，重建祖先核型

准备两张表：`donors.conf` 用来重建祖先，`targets.conf` 用来分析目标物种，可直接沿用前面的五物种示例。**`akr` 至少需要 5 个参考物种**。选择覆盖目标祖先两个子分支、且保留足够染色体共线性的基因组。下面是完整的七物种 `donors.conf` 示例，布局与 `targets.conf` 一致。

```tsv
species	gff	protein	ploidy	fai
Berberis_aquifolium	data/Berberis_aquifolium/genes.gff3	data/Berberis_aquifolium/proteins.fa	4	data/Berberis_aquifolium/genome.fa.fai
Circaeaster_agrestis	data/Circaeaster_agrestis/genes.gff3	data/Circaeaster_agrestis/proteins.fa	4	data/Circaeaster_agrestis/genome.fa.fai
Euptelea_pleiosperma	data/Euptelea_pleiosperma/genes.gff3	data/Euptelea_pleiosperma/proteins.fa	2	data/Euptelea_pleiosperma/genome.fa.fai
Akebia_trifoliata	data/Akebia_trifoliata/genes.gff3	data/Akebia_trifoliata/proteins.fa	4	data/Akebia_trifoliata/genome.fa.fai
Fibraurea_recisa	data/Fibraurea_recisa/genes.gff3	data/Fibraurea_recisa/proteins.fa	2	data/Fibraurea_recisa/genome.fa.fai
Chelidonium_majus	data/Chelidonium_majus/genes.gff3	data/Chelidonium_majus/proteins.fa	2	data/Chelidonium_majus/genome.fa.fai
Ranunculus_sardous	data/Ranunculus_sardous/genes.gff3	data/Ranunculus_sardous/proteins.fa	2	data/Ranunculus_sardous/genome.fa.fai
```

```bash
# 设置重建结果、待建数据库和后续目标投射的独立目录。
akr_dir=results/from-genomes/akr
ag_dir=ag/new-ranunculales
proj_dir=results/from-genomes/project

# 使用参考物种从头计算同源家族和共线性，重建、富集并排序祖先位点。
KT_ORTHOFINDER="$(command -v orthofinder)" KT akr -c donors.conf -o "$akr_dir" -t 16
# 临时指定当前 karyotrace 主环境的 OrthoFinder 2.5.5，仅对这一次 akr 生效。
# -c 是参考物种清单；-o 是新的重建目录；-t 设置上游分析的线程预算。
```

`akr` 自动运行同源推断、共线性分析、串联重复处理、骨架筛选、CAR 聚类、位点富集和排序。完成后先检查以下输出：

| 重建目录下的文件 | 用途 |
| --- | --- |
| `backbone/ancestor.txt`、`ancestor.txt` | 前者是核心集，后者是扩展集。用完整祖先位点 ID 对照两个集合，各集合的位点排名可以不同。 |
| `backbone/modern/<物种>.tsv`、`modern/<物种>.tsv` | 查看一个祖先位点在参考物种中对应哪些现代基因及其坐标。 |
| `cluster/*.pdf` | 查看染色体热图、K 值、层次聚类、轮廓系数、PCA 及两张 OG 热图。可从 `optimal_k.pdf` 和 `silhouette.pdf` 开始。 |
| `metrics/native_cluster_dunn.tsv`、`metrics/final_chromosome_quality.tsv` | 分别查看全局染色体聚类 Dunn 指数和各 CAR 的核心种子质量指标。 |
| `backbone/locus_order.tsv`、`backbone/guide_scores.tsv` | 查看核心集的祖先位点排序及参考物种提供的排序证据。 |

**什么时候用 `KT order`？** 常规重建已经为两个集合排序，可直接建库。如果要用另一套参考物种共线性证据复核核心位点顺序，可单独运行下面的可选步骤。它将结果写入独立目录，后续建库示例仍使用 `akr` 发布的顺序。

```bash
# 可选：用参考物种两两共线性区块复算核心集排序。
KT order --karyotype backbone --ancestor "$akr_dir/backbone/ancestor.txt" \
  --modern "$akr_dir/backbone/modern" --synteny "$akr_dir/synteny" \
  -o results/from-genomes/order-check
# --ancestor 和 --modern 来自同一次参考重建；--synteny 是参考物种间的区块目录。
# --karyotype 选择核心集；-o 是本次排序的新目录，含 ancestor.txt 和 locus_order.tsv。
```

### 2. 画参考物种的图，构建可投射的数据库

```bash
# 绘制重建核心集及七个参考物种的核型图。
KT karplot -c donors.conf -o "$akr_dir" --karyotype backbone
# -c 使用供体清单；-o 读取已有重建；--karyotype backbone 将图写入 backbone/karplot/。

# 绘制参考物种相对于重建祖先的点图。
KT dotplot -c donors.conf -o "$akr_dir" --karyotype backbone --limit-length 10
# -c、-o 和 --karyotype 与上面相同；--limit-length 10 的图写入 backbone/dotplot_wgdi10/。

# 从已完成的重建同时生成核心库、扩展库和共享供体证据。
KT makeag -c donors.conf -o "$akr_dir" --database "$ag_dir" -t 16
# -c 须与重建时的参考清单一致；此处 -o 指向已完成的重建目录。
# --database 才是本步新建的数据库目录；-t 分配给 OrthoFinder 3 和模型训练。
```

建库后应能找到 `$ag_dir/backbone/reference.ag`、`$ag_dir/backbone/reference.hmm`、对应的 `enriched/` 文件和 `shared/orthofinder_core/`。若要查看扩展集的核型图和点图，可将上面的两条绘图命令改用 `--karyotype enriched`，图件会写在重建根目录相应的子目录中。

### 3. 投射目标物种，绘制现代核型图和点图

```bash
# 将 targets.conf 中的目标基因组投射到刚构建的核心库。
KT project -c targets.conf --database "$ag_dir" --karyotype backbone -o "$proj_dir" -t 16
# -c 从本步开始改用目标清单；--database 是上一步的新库；-o 是新的投射目录。

# 用目标物种的投射结果绘制染色体核型图。
KT karplot -c targets.conf -o "$proj_dir" --karyotype backbone
# -o 指向投射结果；--karyotype 与投射时保持一致。

# 对相同目标基因组绘制祖先位点与现代基因的共线性点图。
KT dotplot -c targets.conf -o "$proj_dir" --karyotype backbone --limit-length 10
# --limit-length 控制点图使用的最小区段种子长度；其余参数与核型图相同。
```

此时已有两套现代物种图：`$akr_dir/backbone/karplot/` 中是**参与重建的参考物种**，`$proj_dir/karplot/` 中是**新投射的目标物种**。相应点图在各自的 `dotplot_wgdi10/`。后续要比较哪批基因组，就给拓扑模块提供那批物种的坐标。

### 4. 比较目标物种的拓扑，最后分析稳定基因对

以下命令比较五个**目标物种**。如果只分析建库的参考物种，建库后也可以直接运行这三个模块并省略 `--project`。此时须从供体中选绘图参考，并重新核对分组数量；本例的七个供体只有一个属于毛茛科，且不含甘肃耧斗菜，所以本例的稳定对分析使用目标投射。

```bash
# 以毛茛目样本汇总位点间距离，生成祖先位点的交互图。
KT mlt --database "$ag_dir" --project "$proj_dir" --clade Ranunculales -o results/from-genomes/mlt
# --database 使用新建库；--project 选定目标坐标；--clade 选取加权样本；-o 是新结果目录。

# 比较同一批目标基因组，生成每个基因组一个点的交互图。
KT mgt --database "$ag_dir" --project "$proj_dir" -o results/from-genomes/mgt
# --database 和 --project 与上一条一致，以便复用距离矩阵；-o 单独保存 MGT。

# 将毛茛科与目内其他科比较，并把稳定对映射到甘肃耧斗菜。
KT stable --database "$ag_dir" --project "$proj_dir" \
  --clade Ranunculaceae --reference Aquilegia_kansuensis -o results/from-genomes/stable
# --clade 是统计内群；--reference 是作图参考物种；-o 保存统计表和图件。
```

最终打开 `results/from-genomes/mlt/mlt.html`、`results/from-genomes/mgt/mgt.html` 和 `results/from-genomes/stable/stable-representative.pdf`。要核对每条参考染色体实际画了多少对，查看同一目录中的 `stable-all.chromosome_summary.tsv`；要找具体基因对，查看 `stable-all.mapped_stable_pairs.tsv.gz`，用祖先位点 ID 回查投射目录中的 `modern/Aquilegia_kansuensis.tsv` 即可得到现代基因 ID。
