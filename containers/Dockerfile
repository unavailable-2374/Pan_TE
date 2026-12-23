# Pan_TE container.
#
# Layout (everything the pipeline needs, nothing downloaded at run time):
#   /opt/conda/envs/pan_te          main env from environment.yml (RepeatMasker, RepeatModeler,
#                                   BLAST/rmblast, MAFFT, abPOA, SPOA, HMMER, TRF, cd-hit, ...)
#                                   + the custom tools built by build_tools.sh:
#                                   look4ltrs, FastGA suite, mdl-repeat, dtr/te-* (te-looker 0.3.1)
#   /opt/conda/envs/ClassifyTE_env  isolated Python 3.8 env (scikit-learn 0.23.1, pinned models)
#   /opt/Pan_TE                     this repository (bin/ is on PATH)
#   /opt/ClassifyTE                 ClassifyTE code + trained models, READ-ONLY TEMPLATE.
#                                   ClassifyTE writes k-mer files and compiles Java classes
#                                   inside its own directory, so --model-dir must be a
#                                   writable copy: `pan_te-classifyte-dir <dir>` makes one.
#
# Pinned sources (build args, set by containers/build.sh from this checkout):
#   Look4LTRs and FastGA at the commits recorded as submodules in this repo,
#   mdl-repeat v1.0.1 and te-looker v0.3.0 + patches/te-looker-0.3.1-memory-and-version.patch
#   (the recipe versions; 0.3.1 holds one k-mer buffer instead of two: ~56 GB vs ~110 GB
#   peak for a 3.1 Gb genome).
#
# Build:  sh containers/build.sh      (Docker image + Singularity .sif + smoke test)

FROM debian:12-slim

ARG LOOK4LTRS_COMMIT=d589bb7b4fdcc721607deda55a5ae640917d7ba7
ARG FASTGA_COMMIT=a3c15642703c9d2c6de9d5fadb098f5dc402db63
ARG MDL_REPEAT_TAG=v1.0.1
ARG TE_LOOKER_TAG=v0.3.0
ARG PAN_TE_COMMIT=unknown
ARG CLASSIFYTE_MODELS_GDRIVE_ID=1CuDciG0Ru5zRBhffjQmgJdqSMQB89mfh
ARG MICROMAMBA_URL=https://micro.mamba.pm/api/micromamba/linux-64/latest

LABEL org.opencontainers.image.title="pan_te" \
      org.opencontainers.image.source="https://github.com/MauricioMoldes/Pan_TE" \
      pan_te.commit="${PAN_TE_COMMIT}" \
      pan_te.look4ltrs="${LOOK4LTRS_COMMIT}" \
      pan_te.fastga="${FASTGA_COMMIT}" \
      pan_te.mdl_repeat="${MDL_REPEAT_TAG}" \
      pan_te.te_looker="${TE_LOOKER_TAG}+0.3.1-patch"

ENV DEBIAN_FRONTEND=noninteractive \
    MAMBA_ROOT_PREFIX=/opt/conda

# System basics only; every tool comes from conda or is built below
RUN apt-get update \
 && apt-get install -y --no-install-recommends \
      bzip2 \
      ca-certificates \
      curl \
      git \
      patch \
      procps \
      unzip \
 && rm -rf /var/lib/apt/lists/*

RUN curl -fsSL "${MICROMAMBA_URL}" | tar -xj -C /usr/local bin/micromamba

# ---------------------------------------------------------------- conda environments
COPY environment.yml environment-classifyte.yml /opt/Pan_TE/
RUN micromamba create -y -p /opt/conda/envs/pan_te -f /opt/Pan_TE/environment.yml \
 && micromamba install -y -p /opt/conda/envs/pan_te -c conda-forge gdown \
 && micromamba create -y -p /opt/conda/envs/ClassifyTE_env -f /opt/Pan_TE/environment-classifyte.yml \
 && mkdir -p /opt/Pan_TE/locks \
 && micromamba env export -p /opt/conda/envs/pan_te --explicit > /opt/Pan_TE/locks/pan_te.lock.txt \
 && micromamba env export -p /opt/conda/envs/ClassifyTE_env --explicit > /opt/Pan_TE/locks/ClassifyTE_env.lock.txt \
 && micromamba clean -a -y

ENV CONDA_PREFIX=/opt/conda/envs/pan_te
ENV PATH=/opt/conda/envs/pan_te/bin:${PATH}

# ---------------------------------------------------------------- pipeline code
COPY . /opt/Pan_TE
RUN rm -rf /opt/Pan_TE/.git /opt/Pan_TE/containers/singularity \
 && find /opt/Pan_TE -type d -name __pycache__ -prune -exec rm -rf {} + \
 && chmod 755 /opt/Pan_TE/bin/Pan_TE /opt/Pan_TE/build_tools.sh

# ---------------------------------------------------------------- custom tools (pinned)
# Sources are cloned into /opt/src and handed to build_tools.sh via its PAN_TE_*_SRC
# overrides, so nothing depends on submodules being checked out in the build context.
# The FastGA and mdl-repeat Makefiles hardcode CC = gcc and build_tools.sh checks for cc,
# but conda only installs prefixed compilers; buildbin/ gives them plain names for the
# build step only.
RUN mkdir -p /opt/src && cd /opt/src \
 && git clone https://github.com/unavailable-2374/Look4LTRs.git \
 && git -C Look4LTRs checkout -q "${LOOK4LTRS_COMMIT}" \
 && git clone https://github.com/thegenemyers/FASTGA.git \
 && git -C FASTGA checkout -q "${FASTGA_COMMIT}" \
 && git clone --depth 1 --branch "${MDL_REPEAT_TAG}" https://github.com/unavailable-2374/mdl-repeat.git \
 && git clone --depth 1 --branch "${TE_LOOKER_TAG}" https://github.com/unavailable-2374/te-looker.git \
 && git -C te-looker apply /opt/Pan_TE/patches/te-looker-0.3.1-memory-and-version.patch \
 && mkdir -p /opt/src/buildbin \
 && gcc_c=$(ls /opt/conda/envs/pan_te/bin/*-conda-linux-gnu-gcc | head -1) \
 && gcc_cxx=$(ls /opt/conda/envs/pan_te/bin/*-conda-linux-gnu-g++ | head -1) \
 && ln -s "$gcc_c" /opt/src/buildbin/cc  && ln -s "$gcc_c" /opt/src/buildbin/gcc \
 && ln -s "$gcc_cxx" /opt/src/buildbin/c++ && ln -s "$gcc_cxx" /opt/src/buildbin/g++ \
 && cd /opt/Pan_TE \
 && PATH=/opt/src/buildbin:$PATH \
    PAN_TE_LOOK4LTRS_SRC=/opt/src/Look4LTRs \
    PAN_TE_FASTGA_SRC=/opt/src/FASTGA \
    PAN_TE_MDL_SRC=/opt/src/mdl-repeat \
    PAN_TE_TE_LOOKER_SRC=/opt/src/te-looker \
    JOBS=4 \
    ./build_tools.sh \
 && install -d /opt/conda/envs/pan_te/share/Look4LTRs \
 && install -m 0644 /opt/src/Look4LTRs/build_ltr_library.py \
      /opt/conda/envs/pan_te/share/Look4LTRs/build_ltr_library.py \
 && dtr --version \
 && rm -rf /opt/src /root/.cargo/registry /root/.cargo/git

# ---------------------------------------------------------------- ClassifyTE template
# Code: the copy vendored in this repo. Models: containers/ClassifyTE_Models.zip if it is
# in the build context (manual download), otherwise fetched from Google Drive with gdown.
RUN cp -r /opt/Pan_TE/submodule/ClassifyTE /opt/ClassifyTE \
 && mkdir -p /opt/ClassifyTE/models \
 && zip=/opt/Pan_TE/containers/ClassifyTE_Models.zip \
 && if [ ! -s "$zip" ]; then \
      zip=/tmp/ClassifyTE_Models.zip; \
      gdown "https://drive.google.com/uc?id=${CLASSIFYTE_MODELS_GDRIVE_ID}" -O "$zip"; \
    fi \
 && mkdir -p /tmp/ctm && unzip -q -o "$zip" -d /tmp/ctm \
 && find /tmp/ctm -name '*.pkl' -exec cp {} /opt/ClassifyTE/models/ \; \
 && n=$(ls /opt/ClassifyTE/models/*.pkl | wc -l) && echo "ClassifyTE models: $n" && [ "$n" -gt 0 ] \
 && rm -rf /tmp/ctm /tmp/ClassifyTE_Models.zip /opt/Pan_TE/containers/ClassifyTE_Models.zip \
 && chmod -R a+rX /opt/ClassifyTE

COPY containers/pan_te-classifyte-dir /usr/local/bin/pan_te-classifyte-dir
RUN chmod 755 /usr/local/bin/pan_te-classifyte-dir

ENV PATH=/opt/Pan_TE/bin:${PATH} \
    CLASSIFYTE_ENV_PREFIX=/opt/conda/envs/ClassifyTE_env \
    PAN_TE_LTR_LIBRARY_BUILDER=/opt/conda/envs/pan_te/share/Look4LTRs/build_ltr_library.py \
    PAN_TE_CLASSIFYTE_TEMPLATE=/opt/ClassifyTE \
    PYTHONNOUSERSITE=1

# Fail the build if anything the pipeline calls is missing
COPY containers/smoke_test.sh /opt/Pan_TE/containers/smoke_test.sh
RUN sh /opt/Pan_TE/containers/smoke_test.sh

WORKDIR /data
CMD ["Pan_TE", "--help"]
