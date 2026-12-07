# Stage 1: Build Quantum++
FROM python:3.13-slim-trixie AS builder

# Install build dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    libeigen3-dev \
    git \
    && rm -rf /var/lib/apt/lists/*

# Clone Quantum++ source
RUN git clone --depth 1 --branch main \
    https://github.com/softwareQinc/qpp /opt/qpp

# Build and install Quantum++ into a staging directory
RUN cmake -S /opt/qpp -B /tmp/qpp-build \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/usr/local && \
    cmake --build /tmp/qpp-build --target qpp_qasm -j"$(nproc)" && \
    DESTDIR=/opt/qpp-install cmake --install /tmp/qpp-build && \
    install -Dm755 /tmp/qpp-build/examples/qpp_qasm \
        /opt/qpp-install/usr/local/bin/qpp_qasm


# Stage 2: Quantum++ development environment
FROM python:3.13-slim-trixie

# Install system dependencies for C++ development
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    cmake \
    libeigen3-dev \
    git \
    vim \
    && rm -rf /var/lib/apt/lists/*

# Copy installed Quantum++ headers, CMake files, and qpp_qasm executable
COPY --from=builder /opt/qpp-install/usr/local/ /usr/local/

# Create non-root user for safer execution
RUN useradd -m -c "softwareQ" sq

# Set working directory
WORKDIR /home/sq

# Copy Quantum++ source without compilation artifacts
COPY --from=builder --chown=sq:sq /opt/qpp/ /home/sq/qpp/

# Copy Python dependencies
COPY --chown=sq:sq requirements.txt ./

# Switch to non-root user
USER sq

# Create virtual environment and install Python dependencies
RUN python3 -m venv /home/sq/venv && \
    /home/sq/venv/bin/pip install --no-cache-dir --upgrade pip && \
    /home/sq/venv/bin/pip install --no-cache-dir -r requirements.txt && \
    /home/sq/venv/bin/pip install --no-cache-dir \
        jupyterlab-lsp "python-lsp-server[all]"

# Prepare Jupyter workspace
RUN mkdir -p /home/sq/notebooks
COPY --chown=sq:sq notebooks/ /home/sq/notebooks/

# Ensure virtual environment is used by default
ENV PATH="/home/sq/venv/bin:$PATH"

# Expose Jupyter port and launch notebook server
EXPOSE 8888
CMD ["jupyter", "notebook", "--ip=0.0.0.0", "--no-browser", "--notebook-dir=/home/sq/notebooks"]
