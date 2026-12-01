# KaryoTrace user guide

[中文使用教程](README.zh-CN.md)

KaryoTrace reconstructs ancestral karyotypes from modern genomes, maps genes to ancestral chromosomes, and visualizes conserved gene order with chromosome paintings and synteny dot plots.

This guide uses **KT 1.7.0** and genomes from the order Ranunculales. Choose a workflow based on the data you have.

| Starting material | Workflow |
| --- | --- |
| A KT ancestral database and target genomes with GFF3 annotations and protein sequences | [Project genes onto an existing ancestor](#with-db) |
| Annotated reference genomes from which you want to infer the ancestor | [Reconstruct the ancestor and build a database](#from-genomes) |

Both workflows use the core set to paint chromosomes, draw synteny dot plots, and compare loci and genomes. The final step compares Ranunculaceae with other sampled families in Ranunculales and draws stable locus pairs on *Aquilegia kansuensis*.

## Terms used in this guide

| Term | Meaning |
| --- | --- |
| Donor and target | Donor genomes supply the evidence used to reconstruct the ancestor. Target genomes contain the genes you want to place on that ancestor. A species can serve both roles. |
| CAR and ancestral locus | A CAR is a reconstructed ancestral chromosome, such as `CAR2`. Each ancestral locus has a unique ID and a rank along its CAR. Modern coordinates are measured in base pairs. |
| OG, HOG and copy | An orthogroup (OG) groups genes descended from one gene in the last common ancestor of the species being compared. A hierarchical orthogroup (HOG) traces descendants of one ancestral gene at a particular species-tree node. A family can yield multiple ancestral loci, and a modern species can retain several copies of a locus. Use the full KT locus ID when matching results. |
| Core and extended sets | The core set (`backbone`) contains loci supported by the multi-species reconstruction. The extended set (`enriched`) adds loci during enrichment. Each set has its own locus order. |
| Relative ploidy | The `ploidy` column sets a species-specific copy ceiling relative to the target ancestor. If synteny and duplication history support two copies of an ancestral segment in one species and four in another, enter `2` and `4`. A pairwise depth of 2:2 alone leaves the ancestral ceiling unresolved. |

## Prepare the working directory

Use Bash on Linux x86_64 with Conda initialized. Obtain `KaryoTrace-v1.7.0-linux-x86_64.tar.gz` from your release provider and place it in your analysis directory. Run all commands from that directory. Keep the species lists beside `./KT` and place each genome's inputs under `data/`. The existing-database example reads `ag/ranunculales/`. The reconstruction example builds `ag/new-ranunculales/`.

<details>
<summary>First-time installation of KT and its three analysis environments</summary>

```bash
# Extract the Linux release.
tar -xzf KaryoTrace-v1.7.0-linux-x86_64.tar.gz
# -x extracts the archive, -z reads gzip compression, and -f names the archive.

# Copy the executable into the analysis directory.
install -m 755 KaryoTrace-v1.7.0/target/release/KT ./KT
# -m 755 grants execute permission. ./KT is the local copy used below.

# Check that the executable reports KT 1.7.0.
./KT --version

# Install OrthoFinder 2.5.5, JCVI, HMMER and the R plotting tools for reconstruction.
conda env create -f KaryoTrace-v1.7.0/environment.yml
# -f reads the release environment definition, which names the environment karyotrace.

# Copy the environment so projection also has HMMER, JCVI and the plotting tools.
conda create -n kt-project --clone karyotrace
# -n names the new environment. --clone selects the environment to copy.

# Install OrthoFinder 3 and its alignment and tree tools in the projection environment.
conda install -n kt-project -c conda-forge -c bioconda orthofinder=3.2 diamond famsa fasttree aster
# -n selects kt-project. Each -c adds a channel. The aster package provides astral-pro.

# Create a separate environment for MLT, MGT and stable-pair analysis.
conda create -n kt-egt -c conda-forge python=3.12 pip
# -n names the environment. -c selects the software channel.

# Install the release's pinned EGT and plotting dependencies in kt-egt.
conda run -n kt-egt python -m pip install -r KaryoTrace-v1.7.0/requirements-egt.txt
# conda run -n selects the environment. -m pip runs pip. -r reads the requirements file.

# Initialize the NCBI taxonomy used to resolve species and clades. This needs internet access on first use.
conda run -n kt-egt python -c 'from ete4 import NCBITaxa; NCBITaxa()'
# -c runs the quoted Python statement.
```

Install once. Each workflow below activates the appropriate environment for the next step.

</details>

### Prepare the target species list

Save the following **tab-separated** example as `targets.conf` beside `./KT`. Use a real tab between columns, one row per species, and paths relative to the list's directory. Replace example filenames with your own. The five targets include three Ranunculaceae species and two species from other families, enough to run every step.

```tsv
species	gff	protein	ploidy	fai
Aquilegia_kansuensis	data/Aquilegia_kansuensis/genes.gff3	data/Aquilegia_kansuensis/proteins.fa	2	data/Aquilegia_kansuensis/genome.fa.fai
Aquilegia_vulgaris	data/Aquilegia_vulgaris/genes.gff3	data/Aquilegia_vulgaris/proteins.fa	2	data/Aquilegia_vulgaris/genome.fa.fai
Coptis_chinensis	data/Coptis_chinensis/genes.gff3	data/Coptis_chinensis/proteins.fa	2	data/Coptis_chinensis/genome.fa.fai
Berberis_thunbergii	data/Berberis_thunbergii/genes.gff3	data/Berberis_thunbergii/proteins.fa	2	data/Berberis_thunbergii/genome.fa.fai
Papaver_rhoeas	data/Papaver_rhoeas/genes.gff3	data/Papaver_rhoeas/proteins.fa	2	data/Papaver_rhoeas/genome.fa.fai
```

- **species** — Use a unique name made of letters, digits or underscores. The topology modules translate underscores to spaces for NCBI taxonomy lookup. For assembly aliases, supply `--taxa aliases.tsv` to all three modules. The tab-separated header is `Species` followed by `TaxID`.
- **gff and protein** — Use a GFF3 and protein FASTA from the same annotation release. Keep one representative haplotype and the nuclear chromosomes, with matching annotations and proteins. Remove unplaced scaffolds. KT links protein IDs through the GFF3 gene, transcript and CDS records and retains the longest matching protein per gene.
- **ploidy** — Enter a positive integer supported by synteny and duplication history for your target ancestor.
- **fai** — Supply the FASTA index from the same assembly, with chromosome names matching the GFF3. For example, `samtools faidx data/Aquilegia_kansuensis/genome.fa` creates the index named above. If you omit the fifth column, KT reads GFF3 sequence-region lengths where available and otherwise estimates length from the last annotation. Use the assembly index to paint chromosomes to their true ends.

Use fresh output directories for reconstruction, database creation, projection and each topology analysis. Each KT command prints its log path. Detailed logs are in `KT_logs/`.

<a id="with-db"></a>

## Workflow 1. Project genes onto an existing ancestor

### 1. Map targets to the core set

Place the **complete database directory** from `KT makeag` at `ag/ranunculales/`. A dual-set database contains `backbone/`, `enriched/` and `shared/`. For example, `backbone/reference.ag` records loci, CARs and donor gene coordinates, and `backbone/reference.hmm` contains the corresponding protein profiles. Preserve symbolic links when copying. If you received only a `.ag` file, obtain the matching profiles and donor evidence before starting.

For a single-set database, give `--database` the directory containing `karyotype.txt`. If it contains `backbone`, follow the core-set example. If it contains `enriched`, use `--karyotype enriched` consistently for projection, painting, dot plots and all three topology modules.

```bash
# Activate OrthoFinder 3, HMMER and the plotting tools.
conda activate kt-project

# Search target proteins and use orthology and synteny to assign modern genes to ancestral loci.
./KT project -c targets.conf --database ag/ranunculales --karyotype backbone -o results/with-db/project -t 16
# -c reads the target list. --database points to the existing database.
# --karyotype backbone selects the core set. Projection from a dual-set root defaults to enriched.
# -o names a fresh projection directory. -t gives the number of threads.
```

Open `results/with-db/project/modern/Aquilegia_kansuensis.tsv`. Each row is one assigned gene. `GeneName`, `ChrName`, `Start` and `Stop` identify the modern gene and its coordinates. `Orthogroup` holds the full KT ancestral locus ID and `AncestorCAR` gives its CAR. The projection and neighborhood-conflict counts are in `results/with-db/project/of_projection/summary.tsv`. One target genome is sufficient for projection and both plots below.

### 2. Paint chromosomes and draw synteny dot plots

```bash
# Paint the ancestor and each target genome by CAR.
./KT karplot -c targets.conf -o results/with-db/project --karyotype backbone
# -c selects the species. -o reads the completed projection. --karyotype selects the projected set.

# Plot ancestral loci against modern genes for each target.
./KT dotplot -c targets.conf -o results/with-db/project --karyotype backbone --limit-length 10
# -c, -o and --karyotype select the same inputs. --limit-length 10 seeds a block with at least ten consecutive mapped genes assigned to the same CAR.
```

- **Chromosome painting.** Start with `results/with-db/project/karplot/Ancestor.pdf` for the CAR colors and open `results/with-db/project/karplot/Aquilegia_kansuensis.pdf` for the modern chromosomes. The painting uses the locally reviewed assignment `BlockCAR` when available and otherwise uses `AncestorCAR`.
- **Dot plot.** Open `results/with-db/project/dotplot_wgdi10/Aquilegia_kansuensis.pdf`. The two panels show gene order and coordinates. Each point links an ancestral locus to a modern gene. Runs of either slope can indicate conserved synteny. To inspect all mapped points, repeat the command with `--limit-length 1` and open `dotplot_wgdi1/` in the same projection directory. This setting affects the dot plot only.

### 3. Compare ancestral loci with MLT and genomes with MGT

For each modern genome, KT measures the physical distance between two core loci when both map uniquely to the same chromosome. If a locus is missing or has multiple distinct candidates in that genome, the other genomes with unique placements can still contribute distances for that pair.

```bash
# Activate EGT for topology and stable-pair analysis.
conda activate kt-egt

# Embed ancestral loci using distance patterns across Ranunculales.
./KT mlt --database ag/ranunculales --project results/with-db/project --clade Ranunculales -o results/with-db/mlt
# --database selects the core reference by default. --project supplies modern coordinates.
# --clade selects the samples for phylogenetic weighting. -o names a fresh MLT directory.

# Compare all projected genomes by their locus-pair distance patterns.
./KT mgt --database ag/ranunculales --project results/with-db/project -o results/with-db/mgt
# --database and --project select the same inputs. -o names a fresh MGT directory.
```

| File to open | What one point means | How to read the plot |
| --- | --- | --- |
| `results/with-db/mlt/mlt.html` | An ancestral locus, colored by CAR | Nearby loci have similar distance patterns across the chosen samples. `mlt.df` contains the coordinates and `mlt.npz` the phylogenetically weighted locus matrix. |
| `results/with-db/mgt/mgt.html` | A genome | Nearby genomes have similar locus arrangements in this analysis. Use `mgt.df` for coordinates and the `Unique`, `Ambiguous` and `Missing` columns of `samples.tsv` to check how much evidence each genome contributed. |

MLT requires at least two samples in the selected clade and four ancestral loci. MGT requires at least four genomes. The default UMAP seed is 42, and the neighborhood size is the smaller of 30 and the number of points minus one. This five-genome MGT uses four neighbors. UMAP axes have no physical units. A polyploid genome with few uniquely placed loci can be sensitive to missing data.

All three topology modules default to the core set. With matching inputs and sibling output directories, they share a `.kt-egt/` distance cache. The number of pairs grows quadratically with the locus count. To choose a shared cache location explicitly, pass `--cache results/topology-cache` to each module. Supplying `--project` selects projected genomes. Omitting it selects the database donors.

### 4. Identify stable pairs and draw them on *Aquilegia kansuensis*

```bash
# Compare distance variation inside and outside Ranunculaceae and draw the stable pairs.
./KT stable --database ag/ranunculales --project results/with-db/project \
  --clade Ranunculaceae --reference Aquilegia_kansuensis -o results/with-db/stable
# --clade defines the ingroup. The other projected samples form the outgroup. Each group needs at least two genomes.
# --reference selects the genome for drawing arcs and must match a species name in the list.
# --database and --project reuse the same inputs. -o names a fresh stable-pair directory.
```

Here the ingroup contains the two *Aquilegia* species and *Coptis chinensis*. The outgroup contains *Berberis thunbergii* and *Papaver rhoeas*. EGT requires at least 50% ingroup occupancy by default. It compares the standard deviations of pair distances inside and outside the clade using their log ratio. A standardized score below −2 marks a pair as `stable_in_clade`.

In `results/with-db/stable/`, use these outputs to distinguish statistical support from what can be drawn on the reference.

| Output | What it contains |
| --- | --- |
| `classification/unique_pairs.tsv` | Pair classifications. Select rows with `stable_in_clade == 1` to obtain the statistical stable pairs. `classification/summary_stats.tsv` gives group sizes and class totals. |
| `stable-all.pdf` | All stable pairs whose two loci map uniquely to distinct positions on the same reference chromosome. |
| `stable-representative.pdf` | Up to 30 representative arcs per chromosome. The two lower tracks show the count and proportion of loci from each CAR in genomic windows. |

<a id="from-genomes"></a>

## Workflow 2. Reconstruct the ancestor and build a database

### 1. Choose donors and reconstruct the ancestral karyotype

Use `donors.conf` for reconstruction and the five-species `targets.conf` above for projection. **Reconstruction requires at least five donor species.** Choose genomes that cover both branches descending from the target ancestral node and retain enough chromosome-scale synteny. Save this seven-donor example as a tab-separated `donors.conf`.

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
# Activate OrthoFinder 2.5.5 and the reconstruction tools.
conda activate karyotrace

# Infer gene families and synteny, reconstruct CARs, then enrich and order their loci.
./KT akr -c donors.conf -o results/from-genomes/akr -t 16
# -c reads the donor list. -o names a fresh reconstruction directory. -t sets the upstream thread budget.
```

The reconstruction handles tandem duplicates, selects backbone loci and clusters them into CARs before enrichment and ordering. Inspect these files under `results/from-genomes/akr/`.

| File | What to check |
| --- | --- |
| `backbone/ancestor.txt` and `ancestor.txt` | Core and extended ancestral loci, respectively. Match by full locus ID across sets. Ranks can differ. |
| `backbone/modern/Euptelea_pleiosperma.tsv` and `modern/Euptelea_pleiosperma.tsv` | Modern genes in a donor genome, their coordinates and their assigned ancestral loci in each set. |
| `cluster/optimal_k.pdf` and `cluster/silhouette.pdf` | Choice of K and cluster separation. The same directory contains the chromosome heatmap, dendrogram, PCA and two OG heatmaps. |
| `metrics/native_cluster_dunn.tsv` and `metrics/final_chromosome_quality.tsv` | Global chromosome-clustering Dunn index and per-CAR core-seed quality, respectively. |
| `backbone/locus_order.tsv` and `backbone/guide_scores.tsv` | Core locus order and the evidence contributed by donor genomes. |

**When to use KT order.** Reconstruction already orders both sets. To inspect the core order separately or evaluate another set of donor synteny blocks, run the optional command below. It writes a separate result. The database example uses the order from `akr`.

```bash
# Optionally recalculate the core locus order from pairwise donor synteny.
./KT order --karyotype backbone --ancestor results/from-genomes/akr/backbone/ancestor.txt \
  --modern results/from-genomes/akr/backbone/modern --synteny results/from-genomes/akr/synteny \
  -o results/from-genomes/order-check
# --karyotype selects the core. --ancestor and --modern read the same reconstruction.
# --synteny reads donor blocks. -o receives ancestor.txt and locus_order.tsv for this check.
```

### 2. Plot the donor genomes and build a reusable database

```bash
# Paint the reconstructed core and the seven donor genomes.
./KT karplot -c donors.conf -o results/from-genomes/akr --karyotype backbone
# -c reads the donor list. -o reads the reconstruction. --karyotype backbone writes plots under backbone/karplot/.

# Draw donor-to-ancestor dot plots.
./KT dotplot -c donors.conf -o results/from-genomes/akr --karyotype backbone --limit-length 10
# -c, -o and --karyotype reuse the donor inputs. --limit-length 10 writes plots under backbone/dotplot_wgdi10/.

# Activate OrthoFinder 3 and HMMER for database creation.
conda activate kt-project

# Build both databases and their shared donor evidence from the completed reconstruction.
./KT makeag -c donors.conf -o results/from-genomes/akr --database ag/new-ranunculales -t 16
# -c must match the reconstruction donor list. Here -o reads the completed reconstruction.
# --database names the new database directory. -t allocates threads to OrthoFinder 3 and profile training.
```

Check for `ag/new-ranunculales/backbone/reference.ag`, `ag/new-ranunculales/backbone/reference.hmm`, the matching files in `enriched/`, and `shared/orthofinder_core/` inside the database. To plot the extended set, repeat the two plotting commands with `--karyotype enriched`. Those figures go under the reconstruction root.

### 3. Project the target genomes and plot their chromosomes

```bash
# Map the genomes listed in targets.conf onto the newly built core reference.
./KT project -c targets.conf --database ag/new-ranunculales --karyotype backbone -o results/from-genomes/project -t 16
# -c now reads the target list. --database is the newly built database. --karyotype selects the core.
# -o starts a fresh projection directory. -t sets the number of threads.

# Paint the target genomes from their projected assignments.
./KT karplot -c targets.conf -o results/from-genomes/project --karyotype backbone
# -c selects the targets. -o reads the projection. --karyotype matches the projected set.

# Draw target-to-ancestor dot plots.
./KT dotplot -c targets.conf -o results/from-genomes/project --karyotype backbone --limit-length 10
# --limit-length specifies the minimum block seed length. The other inputs match the painting command.
```

Compare `results/from-genomes/akr/backbone/karplot/` for the **reconstruction donors** with `results/from-genomes/project/karplot/` for the **projected targets**. Each has a sibling `dotplot_wgdi10/` directory.

### 4. Compare the targets and draw clade-stable pairs

The following commands use the five projected genomes. For a donor-only comparison, omit `--project`, select a drawing reference from the donors, and check the group sizes again. The seven example donors include just one Ranunculaceae species. The target panel supplies three and includes *A. kansuensis* for the arc plot.

```bash
# Activate EGT for topology and stable-pair analysis.
conda activate kt-egt

# Summarize locus distances across Ranunculales and draw the interactive locus map.
./KT mlt --database ag/new-ranunculales --project results/from-genomes/project --clade Ranunculales -o results/from-genomes/mlt
# --database reads the new database. --project supplies the targets. --clade selects the weighted samples. -o names the MLT directory.

# Compare the same targets and draw one point per genome.
./KT mgt --database ag/new-ranunculales --project results/from-genomes/project -o results/from-genomes/mgt
# --database and --project reuse the inputs and distance cache. -o names a separate MGT directory.

# Compare Ranunculaceae with the other sampled families and draw stable pairs on A. kansuensis.
./KT stable --database ag/new-ranunculales --project results/from-genomes/project \
  --clade Ranunculaceae --reference Aquilegia_kansuensis -o results/from-genomes/stable
# --clade defines the ingroup. --reference selects the drawing genome. -o receives the tables and figures.
```

Open `results/from-genomes/mlt/mlt.html`, `results/from-genomes/mgt/mgt.html` and `results/from-genomes/stable/stable-representative.pdf`. In `results/from-genomes/stable/`, use `stable-all.chromosome_summary.tsv` for the number of drawable pairs per chromosome and `stable-all.mapped_stable_pairs.tsv.gz` for individual pairs. Look up their full ancestral locus IDs in `results/from-genomes/project/modern/Aquilegia_kansuensis.tsv` to recover the modern gene IDs.
