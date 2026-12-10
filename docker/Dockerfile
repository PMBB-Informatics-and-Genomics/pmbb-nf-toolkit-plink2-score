# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
#   docker build -t pennbiobank/plink2-score:<version> docker/
FROM mambaorg/micromamba:1.5.10
# PLINK version: keep in step with the plink2 pin in environment.yml and the README.
LABEL org.pmbb.plink.version="2.0.0b1.post4" \
      org.opencontainers.image.source="https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-plink2-score"
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
# The env must be on PATH in the image itself: Singularity/Apptainer skips the micromamba
# entrypoint that activates it under Docker (CONVENTIONS.md, Image rule).
ENV PATH=/opt/conda/bin:$PATH \
    MPLBACKEND=Agg
# Smoke test, last. Exec form skips micromamba's activating SHELL, so this runs the way
# Singularity does; CI runs it again without the entrypoint, as a non-root user.
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
