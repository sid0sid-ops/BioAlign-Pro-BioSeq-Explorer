# =====================================================================
# Dockerfile for BioSeq-Explorer (R Shiny Workstation)
# =====================================================================

FROM --platform=linux/amd64 rocker/shiny:4.6.2

# Install system libraries required by Bioconductor & CRAN packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libxt-dev \
    zlib1g-dev \
    libuv1-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    gfortran \
    make \
    gcc \
    g++ \
    && rm -rf /var/lib/apt/lists/*

ENV R_REPOS="https://cloud.r-project.org"
ENV DOWNLOAD_METHOD="libcurl"

WORKDIR /srv/shiny-server

# Remove default Shiny placeholder files
RUN rm -rf /srv/shiny-server/*

# Copy package manifests first to leverage Docker layer caching
COPY requirements.R /srv/shiny-server/requirements.R
COPY utils/install_required_packages.R /srv/shiny-server/utils/install_required_packages.R

# Install CRAN and Bioconductor packages (takes ~15-20 mins on first build)
RUN Rscript requirements.R

# Copy the rest of the application files (.dockerignore excludes node_modules, .git, scratch)
COPY . /srv/shiny-server/

# Set appropriate permissions for the shiny user
RUN mkdir -p /srv/shiny-server/logs && chown -R shiny:shiny /srv/shiny-server

EXPOSE 3838

HEALTHCHECK --interval=30s --timeout=5s --start-period=60s --retries=3 \
  CMD curl -f http://localhost:3838/ || exit 1

CMD ["/usr/bin/shiny-server"]
