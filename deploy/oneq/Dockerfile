ARG PILOT_PLATFORM=linux/amd64
ARG NODE_IMAGE=node:22-bookworm-slim@sha256:c88745c2d38bc82ba20d2bdfdb18423b1d2b8968dbcfc6dbae140044ed14b31e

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

FROM --platform=${PILOT_PLATFORM} python:3.12-slim-bookworm@sha256:632b142d1919e68b62ff253ce73cec78dc0ea7ae7809f096f50e36311ac3d0b2
WORKDIR /app
RUN pip install --no-cache-dir setuptools==80.9.0 wheel==0.45.1 && \
    pip install --no-cache-dir --no-build-isolation numpy==2.2.6 scipy==1.15.3 biopython==1.85 openmm==8.4.0 pdbfixer==1.12.0 && \
    rm /usr/local/lib/python3.12/site-packages/OpenMM.libs/lib/plugins/*OpenCL.so && pip check
COPY src/dvbfixer /usr/local/lib/python3.12/site-packages/dvbfixer
RUN printf '#!/usr/local/bin/python\nfrom dvbfixer.cli import main\nraise SystemExit(main())\n' >/usr/local/bin/dvbfixer && \
    chmod 755 /usr/local/bin/dvbfixer && dvbfixer --version && \
    python -c "import pdbfixer, openmm, dvbfixer.diagnose.pipeline, dvbfixer.renumber" && \
    pip freeze --all >python-inventory.txt && dpkg-query -W >os-inventory.txt && \
    install -d -o 10001 -g 10001 /data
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
