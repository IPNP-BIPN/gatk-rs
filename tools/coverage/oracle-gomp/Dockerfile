# The reference of the replayed commands that name an implementation needing libgomp.so.1, `"image":
# "gomp"` in test_resources/gatk.json: GKL's AVX PairHMM (its libgkl_utils.so) and MUMmer's nucmer.
# The pinned oracle image and nothing else but the distribution's libgomp1, at the version of the GCC
# libraries already in it, so none of them moves. No golden is made here: with the library present
# FASTEST_AVAILABLE takes another implementation than in the pinned image.
# Not under tools/oracle, whose files name the pinned image's cache in CI.
FROM gatk-rs-oracle:4.7.0.0
RUN for attempt in 1 2 3; do \
      apt-get update \
      && apt-get install -y --no-install-recommends libgomp1=16-20260322-1ubuntu1 \
      && break; \
      echo "apt attempt $attempt failed; retrying"; sleep 10; \
    done \
 && ldconfig -p | grep -q libgomp.so.1 \
 && rm -rf /var/lib/apt/lists/*
