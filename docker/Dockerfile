# Build context is docker/ only (CI builds it with `docker build docker/`). Never COPY pipeline
# code here: Nextflow stages bin/ itself.
#
#   docker build -t pennbiobank/gwama-meta-analysis:<version> docker/
FROM mambaorg/micromamba:1.5.10

# NEAT-Plots commit (Manhattan and QQ plots); same pin as pmbb-nf-toolkit-saige-family
ARG NEAT_PLOTS_COMMIT=4032a482fdf4e85488b92bce41fb38f6fb4cea94

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && /opt/conda/bin/python -m pip install --no-deps --no-cache-dir \
        "https://github.com/PMBB-Informatics-and-Genomics/NEAT-Plots/archive/${NEAT_PLOTS_COMMIT}.tar.gz" \
    && micromamba clean -afy

# The env must be on PATH in the image itself: Singularity/Apptainer skips the micromamba
# entrypoint that activates it under Docker (CONVENTIONS.md, Image rule).
ENV PATH=/opt/conda/bin:$PATH \
    MPLBACKEND=Agg

# Smoke test, last. Exec form skips micromamba's activating SHELL, so this runs the way
# Singularity does; CI runs it again without the entrypoint, as a non-root user.
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
