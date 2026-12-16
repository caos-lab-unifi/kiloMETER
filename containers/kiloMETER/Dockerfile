# kiloMETER runtime image
#   - R 4.3 / Bioconductor 3.18
#   - METER 0.3.1 (github.com/caos-lab-unifi/METER, pinned commit)
#   - Bismark 0.25.1
#   - samtools + pysam for the 5base -> Bismark conversion
FROM bioconductor/bioconductor_docker:RELEASE_3_18

LABEL org.opencontainers.image.source="https://github.com/caos-lab-unifi/kiloMETER" \
      org.opencontainers.image.description="kiloMETER: DRAGEN 5-base BAM -> Bismark -> METER" \
      org.opencontainers.image.licenses="MIT"

ARG BISMARK_VERSION=0.25.1
ARG PYSAM_VERSION=0.22.1
# METER 0.3.1: "Add --scaffolds option to bismark command"
ARG METER_COMMIT=7a508da21fc25513ca932d511f7656664df5c480

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
        samtools python3-pip pigz procps \
 && rm -rf /var/lib/apt/lists/*

RUN pip3 install --no-cache-dir "pysam==${PYSAM_VERSION}"

RUN curl -fsSL \
        "https://github.com/FelixKrueger/Bismark/archive/refs/tags/v${BISMARK_VERSION}.tar.gz" \
    | tar -xz -C /opt \
 && ln -s "/opt/Bismark-${BISMARK_VERSION}" /opt/bismark

RUN Rscript -e 'BiocManager::install(c("optparse", "assertthat", "data.table", "R.utils", \
        "dplyr", "EpiDISH", "GenomicRanges", "IRanges"), update = FALSE, ask = FALSE)' \
 && Rscript -e 'for (p in c("optparse","R.utils","EpiDISH","GenomicRanges")) \
        stopifnot(requireNamespace(p, quietly = TRUE))'

RUN curl -fsSL "https://codeload.github.com/caos-lab-unifi/METER/tar.gz/${METER_COMMIT}" \
    | tar -xz -C /tmp \
 && R CMD INSTALL --no-build-vignettes /tmp/METER-${METER_COMMIT} \
 && rm -rf /tmp/METER-${METER_COMMIT} \
 && Rscript -e 'library(METER); cat("METER", as.character(packageVersion("METER")), "\n")'

# Isolate the container from host user libraries (Singularity passes the host
# environment and mounts $HOME by default).
ENV PATH=/opt/bismark:$PATH \
    PYTHONNOUSERSITE=1 \
    R_LIBS_USER=/nonexistent \
    R_PROFILE_USER=/dev/null \
    R_ENVIRON_USER=/dev/null
