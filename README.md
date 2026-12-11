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

The easiest way to use LncKit is through the ready-made Docker image available on Docker Hub: [`lnckit/lnckit`](https://hub.docker.com/r/lnckit/lnckit).

The image includes the LncKit tools, reference databases (UniProt, Rfam, Pfam, and COG, including their available index files), and an example dataset. Therefore, you do not need to run `setup.sh` or download the databases separately.

Only your project folder needs to be mounted into the container when running an analysis.

### 1. Pull the Docker image

Install Docker first:

- **macOS and Windows:** Install [Docker Desktop](https://www.docker.com/products/docker-desktop/).
- **Linux:** Install Docker Engine using the instructions for your distribution.

Pull the LncKit image:

```bash
docker pull lnckit/lnckit:1.0.0
```

Check that the image is available:

```bash
docker images lnckit/lnckit
```

Display the available command-line options:

```bash
docker run --rm lnckit/lnckit:1.0.0 --help
```

The image is stored in Docker's storage and is not available as a normal folder on your computer. LncKit is installed inside the image at `/opt/lnckit`.

To inspect the installation and bundled files:

```bash
docker run --rm -it --entrypoint bash lnckit/lnckit:1.0.0
```

Inside the container, run:

```bash
ls /opt/lnckit
ls /opt/lnckit/example
ls /opt/lnckit/databases
exit
```

### 2. How Docker accesses your project files

Docker uses a mounted folder to make your project files accessible to LncKit. In the following example, the current folder on your computer is mounted as `/work` inside the container:

```bash
docker run --rm -v "$PWD":/work lnckit/lnckit:1.0.0 /work [options]
```

| Command component | Description |
|:---|:---|
| `docker run --rm` | Starts the container and removes it after completion |
| `-v "$PWD":/work` | Mounts the current host directory as `/work` inside the container |
| `lnckit/lnckit:1.0.0` | LncKit Docker image |
| `/work` | Project directory passed to LncKit |
| `[options]` | Additional LncKit command-line options |

**Important:** Paths in `samples.txt` must refer to the container's filesystem. When your project folder is mounted at `/work`, use paths such as `/work/genome.fasta`, not the original host paths such as `/home/user/project/genome.fasta`.

Results are written to the mounted project folder and remain accessible on your computer after the container exits.

### 3. Run the bundled example

The Docker image includes an example dataset containing an Arabidopsis reference genome, annotation, and an NCBI SRA run (`DRR1066976`). The sequencing reads are retrieved from NCBI during execution, so an internet connection is required.

Create a directory and move into it:

```bash
mkdir lnckit_example
cd lnckit_example
```

Copy the bundled example files into the project directory and run LncKit.

**macOS and Linux (without SELinux):**

```bash
docker run --rm \
  -v "$PWD":/work \
  --entrypoint bash \
  lnckit/lnckit:1.0.0 \
  -c "cp -n /opt/lnckit/example/* /work/ && \
      bash /opt/lnckit/lnckit.sh /work \
      --organism plant --aligner hisat2 --threads 4"
```

**Linux with SELinux enabled (e.g., Fedora, RHEL, CentOS, Rocky Linux):**

```bash
sudo docker run --rm \
  -v "$PWD":/work:Z \
  --entrypoint bash \
  lnckit/lnckit:1.0.0 \
  -c "cp -n /opt/lnckit/example/* /work/ && \
      bash /opt/lnckit/lnckit.sh /work \
      --organism plant --aligner hisat2 --threads 4"
```

The `:Z` option gives the container private access to the mounted directory under SELinux. Use it only for a directory dedicated to this container, not a directory shared with other containers or services.

The example files will be available in your local `lnckit_example` directory. To run the example again, use:

```bash
docker run --rm \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --aligner hisat2 --threads 4
```

### 4. Run LncKit using your own data

Create a project directory containing the reference genome, annotation, `samples.txt`, and (if using local reads) your FASTQ files.

Example directory structure:

```text
my_project/
├── samples.txt
├── genome.fasta
├── genome.gtf
└── fastq/
    ├── ctrl1_1.fastq.gz
    ├── ctrl1_2.fastq.gz
    ├── ctrl2_1.fastq.gz
    ├── ctrl2_2.fastq.gz
    └── treat1.fastq.gz
```

The reference annotation can be supplied in GTF or GFF/GFF3 format. Keep the required files inside the mounted project directory so that the container can access them.

Move into the project directory:

```bash
cd my_project
```

Preview the workflow before execution:

```bash
docker run --rm \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --threads 8 --dry-run
```

Run the analysis:

```bash
docker run --rm \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --threads 8
```

For Linux systems with SELinux enabled, use `-v "$PWD":/work:Z` instead of `-v "$PWD":/work`. If Docker requires elevated privileges, prefix the commands with `sudo`.

You can also select particular tools:

```bash
docker run --rm \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --aligner hisat2 \
  --coding cpat,cpc2,plek --threads 8
```

### 5. Prepare the `samples.txt` file

The project sheet must be named `samples.txt` by default. It is a plain-text file containing one comma-separated `key,value` entry per line. Blank lines and lines beginning with `#` are ignored.

| Entry | Description |
|:---|:---|
| `genome_fasta,<path>` | Reference genome in FASTA format |
| `annotation_gtf,<path>` | Reference annotation in GTF format |
| `annotation_gff,<path>` | Reference annotation in GFF/GFF3 format, used instead of GTF |
| `reads_dir,<path>` | Directory containing local FASTQ files; required for local FASTQ input |
| `accession,group` | Header marking the beginning of the sample list |
| `<sample>,<group>` | One sample or SRA accession and its corresponding group |

Provide either `annotation_gtf` or `annotation_gff`, not both. GFF/GFF3 annotation is converted automatically when supplied through the supported GFF input option.

All paths in this file must be valid **inside the container**. For a project mounted at `/work`, use `/work/` paths.

#### A. Example for NCBI SRA input

Use the following format when sequencing data will be downloaded from NCBI:

```text
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
accession,group
SRR1234561,control
SRR1234562,control
SRR1234563,drought
SRR1234564,drought
```

Replace the example accessions and group names with your own. Each row represents one SRA run accession (`SRR`, `ERR`, or `DRR`).

#### B. Example for local FASTQ files

For local sequencing data, include a `reads_dir` entry:

```text
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
reads_dir,/work/fastq
accession,group
ctrl1,control
ctrl2,control
treat1,treated
```

Each sample name must match the beginning of its FASTQ filename. For example:

- `ctrl1` matches `ctrl1_1.fastq.gz` and `ctrl1_2.fastq.gz`.
- `treat1` matches `treat1.fastq.gz`.

LncKit detects paired-end or single-end reads for each sample from the filenames. Both layouts can be used in the same project. Supported read extensions include `.fastq.gz`, `.fastq`, `.fq.gz`, and `.fq`.

#### Creating the file from the terminal

You can create `samples.txt` directly from the command line:

```bash
cat > samples.txt << 'EOF'
genome_fasta,/work/genome.fasta
annotation_gtf,/work/genome.gtf
accession,group
SRR1234561,control
SRR1234562,treated
EOF
```

Alternatively, use a plain-text editor such as VS Code, Notepad, nano, or vim. Avoid saving the file as rich text or with an additional extension such as `samples.txt.txt`.

### 6. Running long analysis

For long-running analyses, Docker can run the container in detached mode:

```bash
docker run -d \
  --name lnckit_run \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --threads 8
```

Monitor the analysis:

```bash
docker logs -f lnckit_run
```

Check whether the container is running:

```bash
docker ps
```

Stop the container if required:

```bash
docker stop lnckit_run
```

Remove the container after it has finished:

```bash
docker rm lnckit_run
```

Pressing `Ctrl+C` while following logs stops log viewing; it does not stop the container.

### 7. Platform-specific notes

**Linux**

- Use `sudo docker` if your account does not have permission to access the Docker daemon.
- On SELinux-enabled systems such as Fedora, RHEL, CentOS, and Rocky Linux, use `:Z` for a private project directory:
  ```bash
  -v "$PWD":/work:Z
  ```
- Files created by a root-running container may be owned by root on the host. If necessary, restore ownership:
  ```bash
  sudo chown -R "$USER":"$(id -gn)" .
  ```

**macOS (Intel and Apple Silicon)**

The Docker image is built for `linux/amd64`.

On Intel Macs, the image can generally be run using the standard Docker commands.

On Apple Silicon Macs (M1–M4), use AMD64 emulation. Add `--platform linux/amd64` to Docker commands, for example:

```bash
docker run --rm \
  --platform linux/amd64 \
  -v "$PWD":/work \
  lnckit/lnckit:1.0.0 \
  /work --organism plant --threads 8
```

In Docker Desktop, enable the available x86_64/AMD64 emulation option and allocate sufficient memory and disk space. Emulation may make analyses slower than on an Intel system.

Keep project directories in locations shared with Docker Desktop, such as your home directory.

**Windows**

Start Docker Desktop before running Docker commands. Use a terminal that supports the shown shell syntax, such as Git Bash or WSL, and ensure that the project directory is shared with Docker Desktop.

**Memory and CPU**

The number of threads should not exceed the CPU resources available to Docker. If a run terminates with `Killed` or exit code `137`, the container may have run out of memory. Increase Docker's memory allocation or reduce the thread count.

### 8. Troubleshooting

| Error or message | Possible cause and solution |
|:---|:---|
| `no input found` | The mounted folder does not contain `samples.txt`, or the sample list is empty. Check the filename and run the command from the correct project directory. |
| `[MISSING] genome_fasta` | The genome path is incorrect or does not refer to a file accessible inside `/work`. |
| `[MISSING] annotation` | Check the GTF/GFF path and ensure the file is inside the mounted project directory. |
| `Cannot connect to the Docker daemon` | Docker Desktop or the Docker service is not running. |
| `Permission denied` on Fedora or another SELinux system | Try mounting the dedicated project folder with `:Z`. |
| `Killed` or exit code `137` | The container may have insufficient memory. Increase Docker memory or reduce the number of threads. |

To inspect the files visible inside the container:

```bash
docker run --rm \
  -v "$PWD":/work \
  --entrypoint ls \
  lnckit/lnckit:1.0.0 \
  -la /work
```

To remove the image and reclaim its disk space when it is no longer required:

```bash
docker rmi lnckit/lnckit:1.0.0
```

### 9. Singularity / Apptainer for HPC systems

Many high-performance computing (HPC) systems provide Apptainer (formerly Singularity) instead of Docker. The Docker Hub image can be converted directly into an Apptainer image.

Pull the image on a system with internet access:

```bash
apptainer pull lnckit.sif docker://lnckit/lnckit:1.0.0
```

Display the available options:

```bash
apptainer run lnckit.sif --help
```

Run LncKit by binding your project directory to `/work`:

```bash
apptainer run \
  -B /path/to/project:/work \
  lnckit.sif \
  /work --organism plant --threads 16
```

Paths in `samples.txt` should refer to the container path, for example `/work/genome.fasta`.

Example PBS submission script:

```bash
#!/bin/bash
#PBS -N lnckit
#PBS -l nodes=1:ppn=16
#PBS -l walltime=48:00:00
#PBS -j oe

cd "$PBS_O_WORKDIR"

apptainer run \
  -B "$PBS_O_WORKDIR":/work \
  /path/to/lnckit.sif \
  /work --organism plant --threads 16
```

If the compute node does not have internet access, download the SRA reads beforehand or use local FASTQ files with a `reads_dir` entry.

### 10. Build the Docker image yourself (optional)

Users who prefer to build the image locally can do so from the unpacked LncKit source directory.

Download the required databases first:

```bash
./download_databases.sh --all
```

Build the Docker image:

```bash
docker build -t lnckit:latest .
```

Run the image:

```bash
docker run --rm \
  -v "$PWD/my_project":/work \
  lnckit:latest \
  /work --organism plant --threads 16
```

For the pre-built Docker image, use the Docker Hub instructions above. No separate database download is required.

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

For plant organisms, CPAT and LncFinder use the plant models from Plant-LncPipe (Tian et al., 2024): `Plant_Hexamer.tsv` and 
  `Plant.logit.RData` for CPAT (coding-probability cutoff 0.46), and `Plant_model.rda` with the training sequences 
  `training_lncRNA.fasta` and `training_mRNA.fasta` for LncFinder. These files are bundled in `databases/`; see [Citation and 
  credits](#citation-and-credits).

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

## For CPAT and LncFinder plant
The plant coding-potential models bundled in `databases/` were obtained from Plant-LncPipe
  (https://github.com/xuechantian/Plant-LncRNA-pipline):

  - `Plant_Hexamer.tsv`, `Plant.logit.RData` - CPAT plant model (cutoff 0.46)
  - `Plant_model.rda` - LncFinder plant model
  - `training_lncRNA.fasta`, `training_mRNA.fasta` - plant training sequences used by LncFinder

  If you use LncKit with `--organism plant`, please also cite:

  Tian X-C, Chen Z-Y, Nie S, Shi T-L, Yan X-M, Bao Y-T, Li Z-C, Ma H-Y, Jia K-H, Zhao W, Mao J-F.
  Plant-LncPipe: a computational pipeline providing significant improvement in plant lncRNA
  identification. Horticulture Research. 2024; uhae041. https://doi.org/10.1093/hr/uhae041

  The human, mouse, fly and zebrafish CPAT models are from CPAT (https://github.com/liguowang/cpat).
  CPC2 and RNAplonc are bundled in `third_party/`; see `third_party/README.md` for their sources and licences.

  ## To cite LncKit
 LncKit: An Integrated Computational Framework for Automated Identification and Classification of lncRNAs from RNA-Seq Data.
 

