ARG PILOT_PLATFORM=linux/amd64
ARG NODE_IMAGE=node:22-bookworm-slim@sha256:c88745c2d38bc82ba20d2bdfdb18423b1d2b8968dbcfc6dbae140044ed14b31e
ARG PYTHON_IMAGE=python:3.12-slim-bookworm@sha256:632b142d1919e68b62ff253ce73cec78dc0ea7ae7809f096f50e36311ac3d0b2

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
RUN node -e "const p=require('./package.json'); const dependencies=Object.fromEntries(['connect','serve-static','@sinclair/typebox'].map(k=>[k,p.dependencies[k]]));require('fs').writeFileSync('package.json',JSON.stringify({dependencies}))" && \
    npm ci --omit=dev --ignore-scripts --no-audit --no-fund && npm ls --all --json >node-inventory.json
# Only portable JS dependencies can cross from the builder to the runtime.
RUN test -z "$(find node_modules -type f \( -name '*.node' -o -name '*.so*' -o -perm /111 \) -print -quit)"

# Copy the target binary without executing it under the builder's QEMU.
FROM --platform=${PILOT_PLATFORM} ${NODE_IMAGE} AS runtime-node

FROM --platform=${PILOT_PLATFORM} ${PYTHON_IMAGE} AS runtime-python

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
ARG PILOT_PLATFORM
ENV PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1
RUN test "$PILOT_PLATFORM" = linux/amd64 && echo "Preparing amd64 wheels on $BUILDPLATFORM" && \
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
RUN mkdir -p /rootfs/app /rootfs/usr/local/bin && install -d -o 10001 -g 10001 /rootfs/data && \
    printf '#!/usr/local/bin/python\nfrom dvbfixer.cli import main\nraise SystemExit(main())\n' >/rootfs/usr/local/bin/dvbfixer && \
    printf '#!/usr/local/bin/python\nfrom dvbfixer.openbabel_cli import obminimize\nobminimize()\n' >/rootfs/usr/local/bin/obminimize && \
    chmod 755 /rootfs/usr/local/bin/dvbfixer /rootfs/usr/local/bin/obminimize && \
    install -m 755 /packages/bin/obabel /packages/bin/propka3 /packages/bin/pdbfixer /rootfs/usr/local/bin/ && \
    pip list --format=freeze --path=/base --path=/packages >/rootfs/app/python-inventory.txt && \
    dpkg-query --admindir=/target-dpkg -W -f='${Package}\t${Architecture}\t${Version}\n' >/rootfs/app/os-inventory.txt

# No RUN in any target stage. Verify imports and CLI behavior in the image smoke.
FROM runtime-python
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
# The GUI and CLI share the same BSD-3-Clause text in 0.10.12.
COPY LICENSE GUI-LICENSE
ENV DVBFIXER_SERVER_PROFILE=oneq-pilot DVBFIXER_GUI_DATA_DIR=/data HOME=/tmp TMPDIR=/tmp XDG_CACHE_HOME=/tmp/cache
USER 10001:10001
ENTRYPOINT ["node","dist-server/server.js"]
