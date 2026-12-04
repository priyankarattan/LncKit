# LncKit container - FULLY SELF-CONTAINED: every pipeline tool AND every reference
# database (UniProt/Rfam/Pfam/COG, with their hmmpress/cmpress indexes) AND a ready
# example are baked in. Build once, run anywhere with NO conda, NO compiling, NO
# install and NO downloads - only your own input data is bind-mounted at run time.
# NOTE: baking the databases makes a LARGE image (~15 GB). That is intentional, so a
# run never needs network access (ideal for offline/HPC use).
#
# Build:  docker build -t lnckit:latest .
# Run:    docker run --rm -v /my/project:/work lnckit:latest /work
#         (optional: override the baked databases with your own newer copies by adding
#          -v /my/db:/opt/lnckit/databases )
#
# MEMORY: the conda solve needs RAM. On Docker Desktop (macOS/Windows) raise the limit
# to >= 8 GB (Settings > Resources > Memory); with the default ~2 GB the solve is
# OOM-killed mid-build ("cannot allocate memory" / "Killed  conda env create").
#
# PLATFORM: pinned to linux/amd64 below. bioconda has full package coverage for amd64
# but only partial coverage for aarch64, so an unpinned build on an Apple Silicon Mac
# (which defaults to linux/aarch64) fails with missing tools. amd64 builds identically
# on Intel/AMD Linux, Apple Silicon (via Docker's built-in emulation - slower but
# reliable) and WSL2. Native ARM64 Linux users who want a native image can override:
#   docker build --platform=linux/arm64 -t lnckit:latest .
FROM --platform=linux/amd64 docker.io/condaforge/miniforge3:latest

SHELL ["/bin/bash", "-lc"]

# system build tools (CNCI/PLEK are compiled from source) + basics + a timezone
# (R warns loudly without one during the LncFinder install)
ENV TZ=UTC
RUN apt-get update && apt-get install -y --no-install-recommends \
        git curl unzip make g++ procps ca-certificates tzdata && \
    ln -snf /usr/share/zoneinfo/$TZ /etc/localtime && echo $TZ > /etc/timezone && \
    rm -rf /var/lib/apt/lists/*

# Managed source tools (CNCI/PLEK) go to a FIXED baked path so they resolve for ANY
# user at run time (not $HOME-relative). The reference databases are baked into the
# image at /opt/lnckit/databases, and LNCKIT_DB_DIR points there - so runs find them
# with no download (COPY below brings them in; see .dockerignore for what's kept).
ENV LNCKIT_HOME=/opt/lnckit_share
ENV PYTHONPATH=/opt/lnckit
ENV LNCKIT_DB_DIR=/opt/lnckit/databases

WORKDIR /opt/lnckit
COPY . /opt/lnckit

# Build EVERYTHING at image-build time so a container NEVER stops to install a tool at
# run time, whatever a config selects. LNCKIT_PREINSTALL_ALL=1 makes setup.sh install
# every tool LncKit knows (its doctor() over the full KNOWN_TOOLS list):
#   * the conda envs - lnckit + FEELnc + LncFinder (with the FEELnc libdb fix)
#   * the whole coding-potential ensemble - cpat, cpc2, cnci, plek, lncfinder, Weka/Java
#   * every aligner (hisat2/star/bowtie2/bwa) and assembler, plus BLAST, Trimmomatic, ...
#   * SRA Toolkit (accession download)
# CNCI/PLEK are compiled from source here too, and CNCI/PLEK's Python-2 env is built
# (CPC2 is Python 3 now and runs in the main lnckit env - no Python-2 env needed for it).
# conda is put on PATH so the installer can create that env non-interactively. Any single
# optional tool that fails to build only warns (setup.sh is best-effort there), so the
# image still builds; conda clean trims the solver/package caches to shrink the image.
RUN export PATH=/opt/conda/bin:$PATH && \
    LNCKIT_PREINSTALL_ALL=1 bash setup.sh && \
    conda clean -afy

# run the pipeline in the directory passed as the first argument (your bind-mounted data)
ENTRYPOINT ["bash", "/opt/lnckit/lnckit.sh"]
