# The port's side of a tool under `"$past_the_interpreter": "Rscript"`: the pinned oracle image, so
# the same glibc and the same paths, with R and the two packages the rewritten plot scripts load.
# The distribution's builds, as the oracle-with-r job installs them, so nothing is compiled from CRAN
# and the scripts' own bootstrap finds everything already there.
FROM gatk-rs-oracle:4.7.0.0
RUN for attempt in 1 2 3; do \
      apt-get update \
      && apt-get install -y --no-install-recommends r-base-core r-cran-ggplot2 r-cran-cowplot \
      && break; \
      echo "apt attempt $attempt failed; retrying"; sleep 10; \
    done \
 && Rscript -e 'for (p in c("ggplot2", "cowplot")) library(p, character.only=TRUE)' \
 && rm -rf /var/lib/apt/lists/*
