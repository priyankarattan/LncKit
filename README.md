# LncKit

LncKit is an automated, configuration-driven pipeline for identifying and classifying long non-coding RNAs (lncRNAs) from RNA-seq data. It accepts sequencing data from NCBI SRA or local FASTQ files and uses a reference genome and annotation to produce candidate lncRNAs, intermediate results, and a summary report.

The pipeline runs from the command line and can be resumed if an analysis is interrupted. Intermediate files are retained so that users can inspect the results of individual stages.

## Workflow overview

The default workflow includes sequencing-data retrieval, quality control, trimming, optional replicate merging, reference indexing, read alignment, transcript assembly, comparison with the reference annotation, candidate filtering, expression filtering, ORF filtering, coding-potential assessment, protein-homology screening, known ncRNA filtering, classification, and report generation.

## Installation

Unpack the release archive and move into the directory:

```bash
tar xJf LncKit.tar.xz
cd LncKit
```

Run the setup script from the unpacked LncKit directory:

```bash
bash setup.sh
```

The setup script creates a self-contained micromamba/Conda installation and the environments used by LncKit: `lnckit`, `lnckit_feelnc`, `lnckit_lncfinder`, and `lnckit_py2`.

Download the reference databases required for your analysis:

```bash
./download_databases.sh
```

### Database download options

| Option | Database content | Approximate size |
|:---|:---|---:|
| `--uniprot` | UniProt Swiss-Prot protein database | 0.3 GB |
| `--rfam` | Rfam covariance models for Infernal | 0.7 GB |
| `--cog` | COG protein FASTA database | 1.4 GB |
| `--pfam` or `--pfam-hmm` | Pfam-A profile HMMs (hmmscan protein-domain scan) | 7.9 GB |
| `--homology` | UniProt, Pfam, and COG | 9.6 GB |
| `--all` | UniProt, Rfam, Pfam, and COG | 10.3 GB |
| `--cpat=human` | One CPAT model; supported examples include human, mouse, fly, and zebrafish | Small |
| `--cpat` | All available animal CPAT models | Small |

Database sizes are approximate, include the index files that are built after download (Pfam and Rfam), and may change with new releases. Make sure about 10 GB of disk space is free before downloading everything. The tools and databases are kept within the LncKit installation or configured database directory rather than being installed system-wide.

## Prepare the input files

Create a project folder for the input files and results. The project sheet is usually named `samples.txt`. Edit the supplied template and provide the paths to the reference genome, annotation, and samples.

### Required inputs

| Input | Description |
|:---|:---|
| `samples.txt` | Project sheet containing reference paths and sample or group information |
| Reference genome | Genome sequence in FASTA format |
| Reference annotation | Gene annotation in GTF format; GFF may also be supplied where required |
| FASTQ files or SRA accessions | Sequencing reads for each sample |

### Example `samples.txt` for NCBI SRA input

```text
genome_fasta,/path/to/YourGenome.fasta
annotation_gtf,/path/to/YourAnnotation.gtf
# or supply a GFF instead of the GTF above (LncKit converts it automatically):
# annotation_gff,/path/to/YourAnnotation.gff
accession,group
SRRXXXXXXXX,disease
SRRXXXXXXXX,disease
SRRXXXXXXXX,normal
SRRXXXXXXXX,normal
```

Give the paths to your reference genome (`genome_fasta`) and annotation (`annotation_gtf`), then one `SRR/ERR/DRR` run accession per sample row under the `accession,group` header. Replace the example paths, accessions, and group labels with your own values.

No reference genome is bundled - you supply your own, for whatever organism you study. The file names are arbitrary: LncKit uses whatever path you give and recognises each file's role from the row key (`genome_fasta`, `annotation_gtf`), not from the filename. You may give a **URL** instead of a local path (`http`/`https`/`ftp`) and it is downloaded automatically (`.gz` is unpacked). You supply just ONE annotation: either a GTF (`annotation_gtf`) or a GFF (`annotation_gff`). If you give a GFF, LncKit converts it to GTF automatically and uses it everywhere the annotation is needed, so there is no need to supply both.

### Input options

For SRA input, provide the SRR, ERR, or DRR accession in the sample rows.

For local FASTQ input, add a `reads_dir,<folder>` row giving the path to your FASTQ files, and list sample names that match the FASTQ filename prefixes. By default LncKit auto-detects the read layout for each sample from the filenames - paired-end when it finds matching `_1`/`_2` mate files, otherwise single-end - so you do not need to declare it, and a run that mixes paired-end and single-end samples is handled correctly. Use `--paired` or `--single` only when you want to force one layout for every sample. You can also provide a local FASTQ folder directly through the `--input` option.

### Example `samples.txt` for local FASTQ files

```text
genome_fasta,/path/to/YourGenome.fasta
annotation_gtf,/path/to/YourAnnotation.gtf
# or supply a GFF instead of the GTF above (LncKit converts it automatically):
# annotation_gff,/path/to/YourAnnotation.gff
reads_dir,/path/to/fastq-folder
accession,group
sample1,disease
sample2,disease
sample3,normal
sample4,normal
```

Give the same reference paths as above (any filename, or a URL), a `reads_dir` row with the path to the folder holding your FASTQ files, and one row per sample under `accession,group`. Each sample name must match its FASTQ prefix (`sample1_1.fastq.gz` / `sample1_2.fastq.gz` for paired-end, or `sample1.fastq.gz` for single-end). Both compressed and uncompressed reads are accepted - `.fastq.gz`, `.fastq`, `.fq.gz` and `.fq` all work.

Example:

```bash
./lnckit.sh /path/to/run-folder --input /path/to/fastq-folder
```

## Run LncKit

LncKit is controlled through command-line options. If no options are supplied for a step, the default configuration is used.

### Run the default workflow

```bash
./lnckit.sh /path/to/run-folder
```

### Change selected tools or parameters

```bash
./lnckit.sh /path/to/run-folder --aligner star
./lnckit.sh /path/to/run-folder --organism 1 --coding 1,2,5 --strandness RF
```

The first command selects STAR as the aligner. The second selects the plant organism profile, combines the specified coding-potential tools, and sets the library strandness explicitly to RF (overriding auto-detection).

### Preview the workflow

Use `--dry-run` to display the resolved execution plan without running the pipeline:

```bash
./lnckit.sh /path/to/run-folder --dry-run
```

### Run on a compute node

```bash
nohup ./lnckit.sh /data/project --organism 1 --threads 16 > lnckit.log 2>&1 &
```

Example SLURM submission:

```bash
sbatch --cpus-per-task=16 --wrap \
  "/path/to/LncKit/lnckit.sh /path/to/run-folder --organism 1 --threads 16"
```

Example PBS submission:

```bash
echo "/path/to/LncKit/lnckit.sh /path/to/run-folder --organism 1 --threads 16" \
  | qsub -l nodes=1:ppn=16 -l walltime=48:00:00 -N lnckit
```

## Containers (Docker and Singularity)

The easiest way to use LncKit is the ready-made Docker image on Docker Hub: [`priyankarattan/lnckit`](https://hub.docker.com/r/priyankarattan/lnckit). It already contains every tool, the reference databases (UniProt, Rfam, Pfam, and COG, with their index files), and an example dataset, so there is nothing to install, no `setup.sh`, and no database download. Only your own project folder is given to the container at run time.

Usage is identical to the normal command line: whatever you pass after the image name is handed to `lnckit.sh`, so every option in this document works unchanged.

### 1. Pull the image

Install Docker first ([Docker Desktop](https://www.docker.com/products/docker-desktop/) on macOS and Windows, Docker Engine on Linux), then download the image once (about 20 GB):

```bash
docker pull priyankarattan/lnckit:1.0.0
```

Check that it works:

```bash
docker images priyankarattan/lnckit                 # the image is listed (~20 GB)
docker run --rm priyankarattan/lnckit:1.0.0 --help  # shows all LncKit options
```

The image is stored inside Docker's own storage, not as a normal folder on your computer. LncKit lives at `/opt/lnckit` *inside* the image, so `/opt/lnckit` cannot be opened from the host terminal or file browser - it is reached only through a `docker run` command, as shown below. To look around inside the image:

```bash
docker run --rm -it --entrypoint bash priyankarattan/lnckit:1.0.0
ls /opt/lnckit /opt/lnckit/example /opt/lnckit/databases
exit
```

### 2. How the container sees your files

Every run mounts one folder from your computer into the container, where it is called `/work`:

```bash
docker run --rm -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work [options]
```

| Part of the command | Meaning |
|:---|:---|
| `docker run --rm` | Start LncKit and remove the container when it finishes |
| `-v "$PWD":/work` | Give the current folder to LncKit; inside the container it is called `/work` |
| `priyankarattan/lnckit:1.0.0` | The image that was pulled |
| `/work [options]` | The run folder and the normal LncKit options |

Because the container sees your project folder as `/work`, **every path in `samples.txt` must start with `/work/`**. For example, the file `~/my_project/genome.fasta` on your computer is written as `/work/genome.fasta`. Results are written back into the same project folder on your computer.

### 3. Run the bundled example

The image includes a small example (Arabidopsis genome, annotation, and one SRA run, `DRR1066976`) in `/opt/lnckit/example`. The reads are downloaded from NCBI during the run, so internet access is needed. The following command copies the example into a new folder on your computer and runs it there:

```bash
mkdir lnckit_example && cd lnckit_example

docker run --rm -v "$PWD":/work --entrypoint bash priyankarattan/lnckit:1.0.0 -c \
  "cp -n /opt/lnckit/example/* /work/ && bash /opt/lnckit/lnckit.sh /work --organism plant --aligner hisat2 --threads 4"
```

The folder now holds `genome.fasta`, `genome.gtf`, `genome.gff`, `samples.txt`, and the results. To run the example again later, the files are already there, so the normal command is enough:

```bash
cd lnckit_example
docker run --rm -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work --organism plant --aligner hisat2 --threads 4
```

### 4. Run your own data

**Step 1 - make a project folder** that holds `samples.txt`, the reference files, and (for local reads) the FASTQ files:

```text
my_project/
    samples.txt
    genome.fasta
    genome.gtf                      (or genome.gff / genome.gff3)
    fastq/                          (only for local FASTQ files)
        ctrl1_1.fastq.gz  ctrl1_2.fastq.gz     paired-end: _1 and _2
        ctrl2_1.fastq.gz  ctrl2_2.fastq.gz
        treat1.fastq.gz                        single-end: one file
```

Keep the reference and FASTQ files inside the project folder: the container can only see what is inside the folder that is mounted at `/work`.

**Step 2 - write `samples.txt`** in the project folder (format below).

**Step 3 - preview, then run**, from inside the project folder:

```bash
cd my_project
docker run --rm -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work --organism plant --threads 8 --dry-run
docker run --rm -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work --organism plant --threads 8
```

The dry run prints the resolved plan - genome, annotation, samples, and tools - and reports any missing file as `[MISSING]`. Any other option is added after `/work`, for example:

```bash
docker run --rm -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work \
  --organism plant --aligner hisat2 --coding cpat,cpc2,plek --threads 8
```

For long runs, start the container in the background so the terminal can be closed:

```bash
docker run -d --name lnckit_run -v "$PWD":/work priyankarattan/lnckit:1.0.0 /work --organism plant --threads 8
docker logs -f lnckit_run      # follow progress (Ctrl+C stops following, not the run)
docker ps                      # check whether it is still running
docker stop lnckit_run         # stop the run
docker rm lnckit_run           # remove the finished container (frees the name)
```

### 5. The `samples.txt` format

`samples.txt` is a plain-text file with one comma-separated `key,value` entry per line. It must be named exactly `samples.txt` (any other name has to be given with `--input /work/<name>`). Blank lines and lines starting with `#` are ignored.

| Line | Meaning |
|:---|:---|
| `genome_fasta,<path>` | Reference genome in FASTA format (required) |
| `annotation_gtf,<path>` | Reference annotation in GTF format |
| `annotation_gff,<path>` | Reference annotation in GFF/GFF3 format, used instead of the GTF (converted automatically) |
| `reads_dir,<path>` | Folder with local FASTQ files - only for local reads; leave it out for SRA download |
| `accession,group` | Header line that starts the sample list |
| `<sample>,<group>` | One line per sample: an SRA run accession (`SRR`/`ERR`/`DRR`) or a local FASTQ name prefix, and its group |

Give one annotation, GTF or GFF. Each `<path>` may also be a URL (`https://...`); the file is then downloaded, and a `.gz` file is unpacked automatically. The group is a condition name of your choice (for example `control`, `drought`, `leaf`, `root`); replicates with the same group are pooled unless `--no-merge` is given.

**SRA download** - the reads are downloaded from NCBI:

```text
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
accession,group
SRR1234561,control
SRR1234562,control
SRR1234563,drought
SRR1234564,drought
```

**Local FASTQ files** - the reads are taken from `reads_dir`:

```text
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
reads_dir,/work/fastq
accession,group
ctrl1,control
ctrl2,control
treat1,treated
```

Each sample name is the start of its FASTQ file name: `ctrl1` matches `ctrl1_1.fastq.gz` + `ctrl1_2.fastq.gz` (paired-end), and `treat1` matches `treat1.fastq.gz` (single-end). The layout is detected per sample, and `.fastq.gz`, `.fastq`, `.fq.gz`, and `.fq` are all accepted.

The file can be written with any plain-text editor (`nano`, `vim`, VS Code, Notepad, or TextEdit after **Format > Make Plain Text**), or directly from the terminal:

```bash
cd my_project
cat > samples.txt << 'EOF'
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
accession,group
SRR1234561,control
SRR1234562,treated
EOF
```

Avoid word processors and spreadsheets: they can save rich text (`.rtf`) or add hidden extensions such as `samples.txt.txt`, and LncKit then reports `no input found`.

### 6. Platform notes

- **Linux:** put `sudo` before `docker` unless your user is in the `docker` group. On SELinux systems (Fedora, RHEL, CentOS, Rocky) add `:z` to the mount, `-v "$PWD":/work:z`, otherwise the container cannot read the folder. Files written by the container belong to root; take them back with `sudo chown -R $USER:$USER .`.
- **macOS (Apple Silicon, M1-M4):** the image is built for `linux/amd64` and runs through emulation. Add `--platform linux/amd64` after `docker pull` and after `docker run`, turn on *Use Rosetta for x86_64/amd64 emulation* in Docker Desktop > Settings > General, and give Docker Desktop at least 8 GB of memory and 60 GB of disk (Settings > Resources). Emulated runs are slower; if STAR fails under emulation, use `--aligner hisat2`. Keep projects under your home folder (`/Users/...`), which Docker Desktop shares by default.
- **macOS and Windows:** start Docker Desktop before running `docker`; the error `Cannot connect to the Docker daemon` means it is not running.
- **Threads and memory:** `--threads` should not exceed the CPUs available to Docker. A run that stops with `Killed` or exit code 137 ran out of memory.

### Troubleshooting

| Message | Cause and fix |
|:---|:---|
| `no input found` | `/work` holds no `samples.txt`, or it has no sample lines. Run the command from inside the project folder, check the exact file name with `ls -la`, and make sure `/work` follows the image name |
| `[MISSING] genome_fasta` (or annotation) | A path in `samples.txt` does not start with `/work/`, or the file is outside the project folder |
| `Cannot connect to the Docker daemon` | Docker Desktop or the Docker service is not running |
| `Permission denied` on Linux | Add `:z` to the mount on SELinux systems, or use `sudo` |

To check what the container sees in `/work`:

```bash
docker run --rm -v "$PWD":/work --entrypoint ls priyankarattan/lnckit:1.0.0 -la /work
```

To remove the image later (frees about 20 GB): `docker rmi priyankarattan/lnckit:1.0.0`.

### Singularity / Apptainer (HPC)

Most HPC systems provide Apptainer (formerly Singularity) instead of Docker. Apptainer can convert the Docker Hub image directly, so nothing needs to be built, and the databases are included:

```bash
# Pull once (creates lnckit.sif)
apptainer pull lnckit.sif docker://priyankarattan/lnckit:1.0.0

# See all options
apptainer run lnckit.sif --help

# Run: bind the project folder to /work (paths in samples.txt start with /work/)
apptainer run -B /path/to/project:/work lnckit.sif /work --organism plant --threads 16
```

Containers run without an interactive terminal, so LncKit uses its non-interactive mode automatically, which makes the images suitable for batch schedulers. Example PBS job using the image:

```bash
#!/bin/bash
#PBS -N lnckit
#PBS -l nodes=1:ppn=16
#PBS -l walltime=48:00:00
#PBS -j oe

cd "$PBS_O_WORKDIR"
apptainer run -B "$PBS_O_WORKDIR":/work /path/to/lnckit.sif /work --organism plant --threads 16
```

Pull the image on a node with internet access (usually the login node). If the compute node has no internet, fetch the SRA reads beforehand or use local FASTQ files with a `reads_dir` row or the `--input` option, because the sequencing-data retrieval step needs network access.

### Build the images yourself (optional)

The images can also be built from the unpacked LncKit directory instead of being pulled.

**Docker:** the reference databases are copied into the image, so download them first, then build:

```bash
./download_databases.sh --all
docker build -t lnckit:latest .
docker run --rm -v "$PWD/my_project":/work lnckit:latest /work --organism plant --threads 16
```

**Singularity / Apptainer:** this image does not contain the databases; they are downloaded on the host and bound into the container at `/db`:

```bash
./download_databases.sh                                  # into the databases/ folder, by default
apptainer build --fakeroot lnckit.sif Singularity.def    # no root needed with --fakeroot
apptainer run -B /path/to/project:/work -B /path/to/databases:/db \
  lnckit.sif /work --organism plant --threads 16
```

## Command-line options

Unless stated otherwise, each option is optional and the default setting is used when it is not supplied. Tool selections can generally be provided by name or by number.

### Input and read layout

| Option | Description |
|:---|:---|
| `--input <path>` | Path to `samples.txt` or a local FASTQ directory |
| `--paired` | Force paired-end read handling for all samples (overrides the default per-sample auto-detection) |
| `--single` | Force single-end read handling for all samples (overrides the default per-sample auto-detection) |
| `--merge` | Pool replicates by group before alignment; enabled by default |
| `--no-merge` | Disable replicate merging |

### Tool selection

| Option | Available values |
|:---|:---|
| `--organism` | `1=plant`, `2=human`, `3=mouse`, `4=fly`, `5=zebrafish`, `6=other` |
| `--strandness` | `1=auto`, `2=RF`, `3=FR`, `4=none` (auto is the default) |
| `--qc` | `1=fastqc`, `2=fastp`, `3=multiqc` |
| `--trim` | `1=fastp`, `2=trimmomatic`, `3=cutadapt` |
| `--aligner` | `1=hisat2`, `2=star`, `3=bowtie2`, `4=bwa` |
| `--assembler` | `1=stringtie`, `2=cufflinks` |
| `--coding` | `1=cpat`, `2=cpc2`, `3=cnci`, `4=plek`, `5=lncfinder`, `6=rnaplonc` |
| `--consensus` | `all`, `majority`, or a minimum number of supporting tools |
| `--protein` | `1=diamond`, `2=blastx` |
| `--housekeeping` | `1=infernal`, `2=blastn`, `3=none` |
| `--classifier` | `1=feelnc`, `2=gffcompare` |

Multiple coding-potential tools can be selected as a comma-separated list. For example:

```bash
./lnckit.sh /path/to/run-folder --coding 1,2,5
```

The `--consensus` option controls how the coding-potential results are combined:

| Setting | Meaning |
|:---|:---|
| `all` | Retain a candidate only when every selected tool predicts it to be non-coding |
| `majority` | Retain a candidate when more than half of the selected tools predict it to be non-coding |
| `N` | Retain a candidate when at least N tools predict it to be non-coding |

For example, `--consensus 3` requires at least three selected tools to classify a candidate as non-coding.

### Run control

| Option | Description |
|:---|:---|
| `-c, --config <file.yaml>` | Use a custom configuration file instead of `pipeline.yaml` |
| `-o, --output <dir>` | Set the output directory |
| `-p, --threads <N>` | Set the number of CPU threads |
| `--from <step>` | Start execution from a specified step |
| `--until <step>` | Stop execution after a specified step |
| `--dry-run` | Print the resolved execution plan without running the pipeline |
| `--help` | Display available command-line options |

Short forms include `-i` for `--input`, `-org` for `--organism`, `-str` for `--strandness`, `-a` for `--aligner`, `-o` for `--output`, `-c` for `--config`, and `-p` for `--threads`.

## Default settings

| Workflow setting | Default |
|:---|:---|
| Organism | `other` (works for any organism; selects species-specific coding-potential models when set to plant/human/mouse/fly/zebrafish) |
| Quality control | `fastp` |
| Trimming | `fastp` |
| Aligner | `hisat2` |
| Assembler | `stringtie` |
| Strandness | `auto` (detects RF/FR/unstranded from the aligned reads; falls back to unstranded if the signal is weak or ambiguous) |
| Protein-homology tool | `diamond` |
| Known ncRNA filtering | `infernal` |
| Classifier | `feelnc` |
| Candidate filtering | FEELnc; minimum transcript length of 200 nt, exon-structure rules, and mRNA-overlap filtering |
| Coding-potential assessment | CPAT, CPC2, CNCI, PLEK, LncFinder, and RNAplonc (RNAplonc is applied for plant organisms only) |
| Coding-potential consensus | Majority |
| Read layout | `auto` (detects paired-end vs single-end per sample from the FASTQ filenames; override for all samples with `--paired` or `--single`) |
| Input source | SRA accessions listed in `samples.txt` |

## Library strandedness

By default (`strandness: auto`), LncKit infers the library type from the aligned reads before assembly: it compares the strand that the splice-aware aligner assigns to each spliced read (the `XS` tag) against the read's own mapped strand, the way RSeQC's `infer_experiment` does. It commits to `RF` (dUTP first-strand, the most common) or `FR` (second-strand) only when the evidence is overwhelming and based on enough reads; otherwise it falls back to unstranded, so it never mis-assigns strand. The decision is written to the run log.

This matters for lncRNA discovery specifically: running genuinely stranded data as unstranded silently loses antisense and mono-exonic lncRNAs (StringTie cannot strand them, and they are then dropped). If you already know your library type, set it explicitly with `--strandness RF` (or `FR`, or `none`), or in `pipeline.yaml`; an explicit value always skips detection.

## Choosing tools

HISAT2 is the default aligner and is splice-aware, making it suitable for RNA-seq. STAR is also splice-aware and may require substantially more memory. Bowtie2 and BWA are not splice-aware and are intended only when reproducing a protocol that specifically requires them; they are generally not recommended for transcript assembly in lncRNA discovery.

`fastp` performs quality filtering and trimming and produces a quality report. FastQC generates quality-control reports, while MultiQC combines reports from multiple samples. Trimmomatic and Cutadapt are available as alternative trimming tools.

The default coding-potential analysis uses five tools (CPAT, CPC2, CNCI, PLEK, and LncFinder), with RNAplonc added for plant organisms, combined under a majority-consensus rule. The `--consensus` option can be changed to make the selection stricter or more permissive.

Note on Apple Silicon Macs and ARM Linux: CNCI and PLEK are Python 2 tools, and FEELnc relies on a compiled helper (`kmerinshort`); conda has no Apple Silicon (`osx-arm64`) build for these. On Apple Silicon, LncKit builds their isolated environments as Intel (`osx-64`) and runs them under Rosetta 2 (which `setup.sh` installs automatically), so the full ensemble works natively with no manual steps. Intel Macs and Linux x86_64 run everything directly. ARM Linux (`linux-aarch64`) has neither a Python 2.7 build nor Rosetta, so CNCI and PLEK are skipped there with an informational note and the consensus denominator adjusts to the tools that ran. CPC2 runs on Python 3 on every platform. RNAplonc (used for plant organisms only) depends on `txCdsPredict`, a Linux x86_64 binary with no macOS or ARM build, so it runs on Linux x86_64 and in Docker only; on other platforms it is skipped with an informational note and the plant ensemble continues with its other voters. The optional Cufflinks assembler uses the official prebuilt Linux x86_64 or macOS x86_64 binary (the macOS one also runs on Apple Silicon under Rosetta 2); ARM Linux has no Cufflinks build, so use the default StringTie assembler there, which runs on every platform. To run the complete ensemble anywhere with zero setup, use the LncKit Docker image (`linux/amd64`), which bundles everything.

## Protein-homology databases

UniProt, COG, and Pfam are used by the protein-homology screening stage; they are not coding-potential predictors. Download the databases you intend to use with `download_databases.sh`. Databases found in the configured reference directory may be detected automatically. You can also specify database paths in the `reference.protein_db` section of `pipeline.yaml`.

## Output files

By default, LncKit writes results to `lnckit_output/`. Intermediate files are retained to support inspection and troubleshooting.

| Directory | Contents |
|:---|:---|
| `raw_reads/` | Downloaded or supplied FASTQ files |
| `trimmed_reads/` | Adapter- and quality-trimmed reads |
| `merged_reads/` | Replicates pooled by group, when merging is enabled |
| `qc/` | Quality-control reports |
| `alignment/` | Alignment files, including sorted BAM files |
| `assembly/` | Per-sample and merged transcript assemblies |
| `coding_prediction/` | Coding-potential prediction results |
| Other filtering directories | Candidate-filtering, protein-homology, known ncRNA, and classification results |
| `final/` | Final lncRNA outputs |
| `reports/` | Summary reports |
| `logs/` | Execution logs |

The final output includes the candidate lncRNA set and a summary report. Exact files and directories may depend on the selected tools and configuration.

## Configuration

Use `pipeline.yaml` to change default tools, thresholds, expression settings, ORF settings, coding-potential consensus rules, and other supported parameters.

Configuration precedence is:

1. Packaged defaults
2. User YAML configuration
3. Command-line options

Command-line options override YAML settings, and YAML settings override packaged defaults. For reference paths (genome and annotation), the project sheet (`samples.txt`) takes precedence over `pipeline.yaml`. There is no filename-based auto-detection: you always give an explicit path or URL.

## Resuming an analysis

LncKit retains intermediate files and supports resuming an interrupted run. Re-run the command with the same project folder and configuration to continue from the available checkpoint. Review the execution plan and logs if the previous run stopped unexpectedly.

## Notes

Use a splice-aware aligner, such as HISAT2 or STAR, for standard RNA-seq transcript assembly. Bowtie2 and BWA are included as selectable options for compatibility with specific workflows, but they are not splice-aware.

Review the execution plan before running a large analysis, particularly when downloading large reference databases or using STAR with limited memory.

For the complete option list, run:

```bash
./lnckit.sh --help
```
