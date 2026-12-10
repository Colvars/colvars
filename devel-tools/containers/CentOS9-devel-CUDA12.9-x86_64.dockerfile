FROM ghcr.io/colvars/devel-containers:CentOS9-devel-x86_64

LABEL org.opencontainers.image.description="Development environment for CentOS Stream Linux 9 with CUDA 12.9"

SHELL ["/bin/bash", "-c"]

RUN dnf -y config-manager --add-repo https://developer.download.nvidia.com/compute/cuda/repos/rhel9/x86_64/cuda-rhel9.repo && \
    dnf -y clean all && \
    dnf -y install cuda-toolkit-12-9 && \
    dnf -y clean all

CMD ["/bin/bash", "-l"]
