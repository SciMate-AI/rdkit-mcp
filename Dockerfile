FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    libxext6 \
    libxrender1 \
    libsm6 \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt ./
RUN python -m pip install --upgrade pip && pip install -r requirements.txt

COPY pyproject.toml README.md run_server.py server.py ./
COPY src ./src
COPY docker/start.sh ./docker/start.sh

RUN pip install -e . && mkdir -p /app/viewer_artifacts

EXPOSE 8080

ENTRYPOINT ["./docker/start.sh"]
