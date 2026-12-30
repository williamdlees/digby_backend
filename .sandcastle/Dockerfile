FROM node:22-bookworm

# Install system dependencies (git, curl, jq)
RUN apt-get update && apt-get install -y --no-install-recommends \
  git curl jq ca-certificates && rm -rf /var/lib/apt/lists/*

# Install Chromium's runtime library dependencies. Playwright cannot run
# apt-get for its own deps when the agent user is non-root, so they are
# preinstalled into the image (this was the "missing system libraries" failure).
RUN apt-get update && apt-get install -y --no-install-recommends \
  libnss3 libnspr4 libatk1.0-0 libatk-bridge2.0-0 libcups2 libdrm2 \
  libxkbcommon0 libxcomposite1 libxdamage1 libxfixes3 libxrandr2 \
  libgbm1 libasound2 libpango-1.0-0 libcairo2 libatspi2.0-0 \
  libx11-xcb1 libxi6 libxss1 libxcb-shm0 libxcb-render0 \
  fonts-liberation xvfb xauth && rm -rf /var/lib/apt/lists/*

# Build-args for UID/GID alignment: sandcastle docker build-image
# defaults these to the host user's UID/GID so image-built files
# and bind-mounted files share an owner without runtime chown.
ARG AGENT_UID=1000
ARG AGENT_GID=1000

# Rename the base image's "node" user to "agent" and align UID/GID (as root).
RUN groupmod -o -g $AGENT_GID node && usermod -o -u $AGENT_UID -g $AGENT_GID -d /home/agent -m -l agent node

# Bake Playwright + chromium into the image. Done as root (before USER switch)
# so no download is needed at runtime; pin a patch matching @playwright/test.
ARG PLAYWRIGHT_VERSION=1.65.1
RUN mkdir -p /opt/ms-playwright && chown ${AGENT_UID}:${AGENT_GID} /opt/ms-playwright \
  && HOME=/root PLAYWRIGHT_BROWSERS_PATH=/opt/ms-playwright npm install -g playwright@${PLAYWRIGHT_VERSION} \
  && HOME=/root PLAYWRIGHT_BROWSERS_PATH=/opt/ms-playwright npx playwright install chromium

# Install gh CLI (keyring + apt source, official cli.github.com).
RUN curl -fsSL https://cli.github.com/packages/githubcli-archive-keyring.gpg \
      | dd of=/usr/share/keyrings/githubcli-archive-keyring.gpg && \
    chmod go+r /usr/share/keyrings/githubcli-archive-keyring.gpg && \
    echo "deb [arch=$(dpkg --print-architecture) signed-by=/usr/share/keyrings/githubcli-archive-keyring.gpg] https://cli.github.com/packages stable main" \
      > /etc/apt/sources.list.d/github-cli.list && \
    apt-get update && apt-get install -y --no-install-recommends gh \
      default-libmysqlclient-dev build-essential pkg-config \
    && rm -rf /var/lib/apt/lists/*

# Switch to the agent user for everything from here on down.
USER ${AGENT_UID}:${AGENT_GID}
ENV HOME=/home/agent \
  PATH="/home/agent/.local/bin:$PATH" \
  PLAYWRIGHT_BROWSERS_PATH=/opt/ms-playwright

# Install Claude Code CLI as the agent user into ~/.local/bin (already on PATH).
# Sandcastle launches `claude` inside this container, so it must be installed here.
RUN curl -fsSL https://claude.ai/install.sh | bash

WORKDIR /home/agent

# Install miniconda and wire it into the agent's shell (conda init + PATH) so
# python/pip resolve to a real environment without manual activation.
RUN curl -O https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh && \
    bash Miniconda3-latest-Linux-x86_64.sh -b -p /home/agent/miniconda && \
    rm Miniconda3-latest-Linux-x86_64.sh

# Create digby_backend314, the Python 3.14 environment that CI and tests validate against
# (see .github/workflows/tests.yml and tests/README.md), and install app + test
# dependencies into it at build time so sandcastle agents can run tests/lint out
# of the box. Build context is the repo root, so requirements are copied in first.
# COPY's default owner is root while RUN runs as the agent user, so take
# ownership on copy; pip reads them read-only. The staging files intentionally
# stay in the image (~kB) — cleanup via chown/rm hit permission walls that cost
# several failed builds before we gave up on it.
COPY --chown=${AGENT_UID}:${AGENT_GID} requirements.txt requirements-test.txt /home/agent/.repo-requirements/
RUN /home/agent/miniconda/bin/conda tos accept --override-channels \
      --channel https://repo.anaconda.com/pkgs/main \
    && /home/agent/miniconda/bin/conda tos accept --override-channels \
      --channel https://repo.anaconda.com/pkgs/r \
    && /home/agent/miniconda/bin/conda create -y -q -n digby_backend314 python=3.14 \
    && /home/agent/miniconda/envs/digby_backend314/bin/pip install --no-input \
      -r /home/agent/.repo-requirements/requirements-test.txt

# Keep conda available interactively (`conda activate digby_backend314`) but disable the
# default base activation, which would otherwise shadow digby_backend314 on PATH.
RUN /home/agent/miniconda/bin/conda config --set auto_activate_base false && \
    /home/agent/miniconda/bin/conda init bash

# Make the digby_backend314 environment's python/pip/flake8 first on PATH: `python`
# resolves directly to Python 3.14 in non-login shells (docker exec) without
# needing conda activation.
ENV CONDA_PREFIX=/home/agent/miniconda/envs/digby_backend314 \
  PATH="/home/agent/miniconda/envs/digby_backend314/bin:/home/agent/.local/bin:/home/agent/miniconda/bin:$PATH"

# In worktree sandbox mode, Sandcastle bind-mounts the git worktree at
# /home/agent/workspace and overrides the working directory to that path.
ENTRYPOINT ["sleep", "infinity"]