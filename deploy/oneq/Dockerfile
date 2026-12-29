# DVBFixer on OneQ: edit PROFILE below, then click Deploy.
#   full  - Web GUI with the full CPU stack (default)
#   demo  - Web GUI with a lightweight CPU stack
#   cli   - Full CPU stack for the OneQ terminal; no HTTP port
ARG PROFILE=full

# Build settings
ARG ONEQ_PLATFORM=linux/amd64
ARG NODE_IMAGE=mirror.gcr.io/library/node:22-bookworm-slim@sha256:c88745c2d38bc82ba20d2bdfdb18423b1d2b8968dbcfc6dbae140044ed14b31e
ARG PYTHON_IMAGE=mirror.gcr.io/library/python:3.12-slim-bookworm@sha256:632b142d1919e68b62ff253ce73cec78dc0ea7ae7809f096f50e36311ac3d0b2
ARG MAMBA_IMAGE=mirror.gcr.io/mambaorg/micromamba:2.9.0@sha256:7b93def90e48d6d7744938e31c29172e03b19bc9f56f0db512039f18efd21529

# Run npm, V8, Rollup and esbuild natively even on ARM BuildKit workers.
FROM --platform=$BUILDPLATFORM ${NODE_IMAGE} AS web
ARG BUILDPLATFORM
WORKDIR /app
ENV npm_config_legacy_peer_deps=true
COPY gui/package*.json ./
COPY gui/scripts ./scripts
RUN echo "Building GUI on $BUILDPLATFORM" && node -p 'process.arch' && npm ci --no-audit --no-fund
COPY gui/ .
RUN npm run build
RUN find node_modules -type f \( -iname 'license*' -o -iname 'notice*' -o -iname 'copying*' \) \
    -print0 | tar --null -T - -czf client-notices.tar.gz
# Use the root lock and just the external packages imported by the server.
WORKDIR /runtime
COPY gui/package*.json ./
RUN node -e "const p=require('./package.json'); const dependencies=Object.fromEntries(['connect','serve-static','@sinclair/typebox','hash-wasm'].map(k=>[k,p.dependencies[k]]));require('fs').writeFileSync('package.json',JSON.stringify({dependencies}))" && \
    npm ci --omit=dev --ignore-scripts --no-audit --no-fund && npm ls --all --json >node-inventory.json
# Only portable JS dependencies can cross from the builder to the runtime.
RUN test -z "$(find node_modules -type f \( -name '*.node' -o -name '*.so*' -o -perm /111 \) -print -quit)"

# Copy the target binary without executing it under the builder's QEMU.
FROM --platform=${ONEQ_PLATFORM} ${NODE_IMAGE} AS runtime-node

FROM --platform=${ONEQ_PLATFORM} ${PYTHON_IMAGE} AS runtime-python

FROM --platform=$BUILDPLATFORM ${MAMBA_IMAGE} AS mamba
FROM --platform=$BUILDPLATFORM ${PYTHON_IMAGE} AS cpu
ARG ONEQ_PLATFORM
COPY --from=mamba /bin/micromamba /bin/micromamba
COPY deploy/oneq/cpu-linux-64.lock /
# Keep runtime data, SSL, notices and share/doc. Split before the first
# snapshot so the exporter can compress independent layers without copy-up.
RUN test "$ONEQ_PLATFORM" = linux/amd64 && \
    micromamba create -y --no-rc --platform linux-64 --no-pyc --skip-run-link-scripts \
    -r /mamba -p /opt/cpu -f /cpu-linux-64.lock && \
    test "$(find /opt/cpu -name '*post-link*' -printf '%f\n' | sort | xargs)" = ".modeller-post-link.sh .openmpi-post-link.sh" && \
    rm -rf /mamba /opt/cpu/etc/conda/test-files /opt/cpu/share/man /opt/cpu/share/info \
        /opt/cpu/lib/pkgconfig /opt/cpu/share/pkgconfig /opt/cpu/lib/cmake && \
    find /opt/cpu ! -type d \( -name '*.pyc' -o -name '*.pyo' -o -name '*.a' -o -name '*.la' \) -delete && \
    find /opt/cpu/include ! -type d \( -name '*.h' -o -name '*.hpp' -o -name '*.hxx' \) -delete && \
    find /opt/cpu -type d -empty -name __pycache__ -delete && \
    mkdir /mkl && mv /opt/cpu/lib/libmkl* /mkl/ && \
    mv /opt/cpu/lib/python3.12 /python-lib && \
    mv /opt/cpu/lib /native-lib
RUN config=/native-lib/modeller-10.8/modlib/modeller/config.py && \
    grep -q '^license = ' "$config" && \
    printf '\nimport os\nfrom pathlib import Path\nif os.getenv("DVBFIXER_MODELLER_FILE"):\n    license = Path(os.environ["DVBFIXER_MODELLER_FILE"]).read_text()\n' >>"$config"

# Open Babel format plugins link against X11 even for headless PDB reads.
# Use signed Bookworm indexes and extract amd64 data without running maintainer scripts.
FROM --platform=$BUILDPLATFORM ${PYTHON_IMAGE} AS libraries
WORKDIR /debs
RUN sed -i 's|http://deb.debian.org|https://deb.debian.org|g' /etc/apt/sources.list.d/debian.sources && \
    apt-get -o APT::Architecture=amd64 update && \
    apt-get -o APT::Architecture=amd64 download libxrender1 libxext6 libx11-6 libx11-data libxcb1 libxau6 libxdmcp6 libbsd0 && \
    mkdir -p /extra/app && \
    for package in *.deb; do \
      dpkg-deb -x "$package" /extra && \
      dpkg-deb -W --showformat='${Package}\t${Architecture}\t${Version}\n' "$package" >>/extra/app/library-inventory.txt || exit 1; \
    done

# PDBFixer is source-only on PyPI. Build its portable wheel natively, then
# resolve the entire runtime in one transaction using only x86-64 or pure wheels.
FROM --platform=$BUILDPLATFORM ${PYTHON_IMAGE} AS science
ARG BUILDPLATFORM
ARG ONEQ_PLATFORM
ENV PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
RUN test "$ONEQ_PLATFORM" = linux/amd64 && echo "Preparing amd64 wheels on $BUILDPLATFORM" && \
    pip install setuptools==80.9.0 wheel==0.45.1 && \
    pip wheel --no-build-isolation --no-deps --wheel-dir=/wheels pdbfixer==1.12.0
RUN pip install --target=/packages --no-compile --only-binary=:all: \
    --platform manylinux_2_34_x86_64 --platform manylinux_2_28_x86_64 \
    --platform manylinux_2_17_x86_64 --platform manylinux2014_x86_64 \
    --implementation cp --python-version 3.12 --abi cp312 \
    setuptools==80.9.0 wheel==0.45.1 numpy==2.2.6 scipy==1.15.3 biopython==1.85 \
    propka==3.5.1 gemmi==0.7.5 openbabel-wheel==3.1.1.23 rdkit==2025.9.6 pillow==12.2.0 \
    MDAnalysis==2.10.0 plotly==6.5.0 \
    openmm==8.4.0 /wheels/pdbfixer-1.12.0-py3-none-any.whl && \
    rm /packages/OpenMM.libs/lib/plugins/*OpenCL.so
COPY --from=runtime-python /var/lib/dpkg/status /target-dpkg/status
COPY --from=runtime-python /usr/local/lib/python3.12/site-packages/pip-*.dist-info/ /base/pip.dist-info/
RUN mkdir -p /rootfs/app /rootfs/usr/local/bin && \
    printf '#!/usr/local/bin/python\nfrom dvbfixer.cli import main\nraise SystemExit(main())\n' >/rootfs/usr/local/bin/dvbfixer && \
    printf '#!/usr/local/bin/python\nfrom dvbfixer.openbabel_cli import obminimize\nobminimize()\n' >/rootfs/usr/local/bin/obminimize && \
    chmod 755 /rootfs/usr/local/bin/dvbfixer /rootfs/usr/local/bin/obminimize && \
    install -m 755 /packages/bin/obabel /packages/bin/propka3 /packages/bin/pdbfixer /rootfs/usr/local/bin/ && \
    pip list --format=freeze --path=/base --path=/packages >/rootfs/app/python-inventory.txt && \
    dpkg-query --admindir=/target-dpkg -W -f='${Package}\t${Architecture}\t${Version}\n' >/rootfs/app/os-inventory.txt

# No RUN in any target stage. Verify imports and CLI behavior in the image smoke.
FROM runtime-python AS demo
COPY --from=libraries /extra/ /
COPY --from=science /rootfs/ /
WORKDIR /app
COPY --from=science /packages/ /usr/local/lib/python3.12/site-packages/
COPY src/dvbfixer /usr/local/lib/python3.12/site-packages/dvbfixer
COPY FF/amber19sb.ff/ /usr/local/share/dvbfixer/FF/amber19sb.ff/
COPY --from=runtime-node /usr/local/bin/node /usr/local/bin/node
COPY --from=runtime-node /usr/local/LICENSE /app/NODE-LICENSE
COPY --from=web /runtime/node_modules ./node_modules
COPY --from=web /runtime/node-inventory.json ./
COPY --from=web /app/client-notices.tar.gz ./
COPY --from=web /app/dist ./dist
COPY --from=web /app/dist-server ./dist-server
COPY gui/package.json LICENSE ./
COPY THIRD_PARTY_NOTICES ./THIRD_PARTY_NOTICES
COPY deploy/oneq/OpenMM-Licenses.txt ./THIRD_PARTY_NOTICES/
# The GUI and CLI share the same BSD-3-Clause text.
COPY LICENSE GUI-LICENSE
ENV DVBFIXER_SERVER_PROFILE=oneq-demo DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer HOME=/tmp TMPDIR=/tmp XDG_CACHE_HOME=/tmp/cache
USER 10001:10001
# Reserve $0 for the launcher name and replace the shell so Node receives signals directly.
ENTRYPOINT ["/bin/sh", "-c", "if [ \"${DVBFIXER_SERVER_PROFILE-}\" != oneq-demo ]; then echo 'Demo image requires DVBFIXER_SERVER_PROFILE=oneq-demo' >&2; exit 1; fi; exec /usr/local/bin/node /app/dist-server/server.js \"$@\"", "oneq-demo"]

FROM --platform=$BUILDPLATFORM ${PYTHON_IMAGE} AS cpu-wheels
RUN pip wheel --no-deps -w /wheels openmmforcefields==0.15.1 && \
    pip install --no-deps --no-compile --only-binary=:all: --target=/extras \
    --platform manylinux_2_35_x86_64 --platform manylinux_2_34_x86_64 \
    --platform manylinux_2_28_x86_64 --platform manylinux_2_17_x86_64 --platform manylinux2014_x86_64 \
    --implementation cp --python-version 3.12 --abi cp312 \
    /wheels/*.whl openmm==8.4.0 openbabel-wheel==3.1.1.23 propka==3.5.1 \
    acpype==2026.10.15 typer==0.20.0 click==8.2.1 shellingham==1.5.4 \
    pdb2pqr==3.8.0 mmcif-pdbx==2.1.0 && \
    rm /extras/OpenMM.libs/lib/plugins/*OpenCL.so && \
    sed -i '1s|^#!.*python.*|#!/opt/cpu/bin/python|' /extras/bin/* && \
    mv /extras/bin /scripts && \
    printf '#!/opt/cpu/bin/python\nfrom dvbfixer.cli import main\nraise SystemExit(main())\n' >/scripts/dvbfixer && \
    printf '#!/opt/cpu/bin/python\nfrom dvbfixer.openbabel_cli import obminimize\nobminimize()\n' >/scripts/obminimize && \
    chmod 755 /scripts/*
COPY --from=runtime-python /var/lib/dpkg/status /target-dpkg/status
RUN dpkg-query --admindir=/target-dpkg -W -f='${Package}\t${Architecture}\t${Version}\n' >/os-inventory.txt && \
    pip list --format=freeze --path=/extras >/wheel-inventory.txt && \
    install -d -o 10001 -g 10001 /mounts/data

FROM runtime-python AS cpu-runtime
COPY --from=cpu-wheels /mounts/ /
COPY --from=libraries /extra/ /
COPY --from=cpu /opt/cpu /opt/cpu
COPY --from=cpu /native-lib/ /opt/cpu/lib/
COPY --from=cpu /mkl/ /opt/cpu/lib/
COPY --from=cpu /python-lib/ /opt/cpu/lib/python3.12/
COPY --from=cpu-wheels /extras/ /opt/cpu/lib/python3.12/site-packages/
COPY --from=cpu-wheels /scripts/ /opt/cpu/bin/
COPY src/dvbfixer /opt/cpu/lib/python3.12/site-packages/dvbfixer
COPY FF/amber19sb.ff/ /opt/cpu/share/dvbfixer/FF/amber19sb.ff/
COPY FF/amber99sb-ildn-lipid21.ff/ /opt/cpu/share/dvbfixer/FF/amber99sb-ildn-lipid21.ff/
COPY FF/charmm36_ljpme-jul2022.ff/ /opt/cpu/share/dvbfixer/FF/charmm36_ljpme-jul2022.ff/
WORKDIR /app
COPY --from=cpu-wheels /os-inventory.txt /wheel-inventory.txt ./
COPY LICENSE deploy/oneq/cpu-start.py deploy/oneq/cpu-linux-64.lock ./
COPY THIRD_PARTY_NOTICES ./THIRD_PARTY_NOTICES
COPY deploy/oneq/OpenMM-Licenses.txt ./THIRD_PARTY_NOTICES/
ENV PATH=/opt/cpu/bin:$PATH AMBERHOME=/opt/cpu PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 \
    HOME=/tmp TMPDIR=/tmp XDG_CACHE_HOME=/tmp/cache \
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
USER 10001:10001

FROM cpu-runtime AS cli
WORKDIR /data
# Keep the CLI and its license helper usable even if a mount hides /app.
COPY deploy/oneq/cpu-start.py /opt/cpu/libexec/dvbfixer/cpu-start.py
COPY --chmod=755 deploy/oneq/cli-start.py /opt/cpu/bin/dvbfixer
COPY --chmod=755 deploy/oneq/cli-start.py /app/dvbfixer
ENTRYPOINT ["/opt/cpu/bin/dvbfixer"]
CMD ["--oneq-terminal"]

FROM cpu-runtime AS full
COPY --from=runtime-node /usr/local/bin/node /usr/local/bin/node
COPY --from=runtime-node /usr/local/LICENSE ./NODE-LICENSE
COPY --from=web /runtime/node_modules ./node_modules
COPY --from=web /runtime/node-inventory.json ./
COPY --from=web /app/client-notices.tar.gz ./
COPY --from=web /app/dist ./dist
COPY --from=web /app/dist-server ./dist-server
COPY gui/package.json ./
COPY LICENSE GUI-LICENSE
ENV DVBFIXER_SERVER_PROFILE=oneq-full DVBFIXER_GUI_DATA_DIR=/tmp/dvbfixer
ENTRYPOINT ["/opt/cpu/bin/python","-I","/app/cpu-start.py"]

# Unknown FROM names can resolve to registry images. Require an explicit
# allowlist check on the native builder before exporting the selected image.
FROM --platform=$BUILDPLATFORM ${PYTHON_IMAGE} AS check-profile
ARG PROFILE
RUN case "$PROFILE" in full|demo|cli) printf '%s\n' "$PROFILE" >/profile ;; \
    *) echo "PROFILE must be full, demo or cli" >&2; exit 1 ;; esac

FROM full AS oneq-full
FROM demo AS oneq-demo
FROM cli AS oneq-cli
FROM oneq-${PROFILE} AS release
COPY --from=check-profile /profile /app/profile
