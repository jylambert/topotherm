FROM python:3.13-slim AS base

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /workspace

COPY pyproject.toml README.md LICENSE ./
COPY topotherm ./topotherm

FROM base AS dev

RUN apt-get update \
    && apt-get install -y --no-install-recommends git \
    && rm -rf /var/lib/apt/lists/* \
    && git config --system --add safe.directory /workspace \
    && pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -e ".[dev,docs]"

COPY . .

CMD ["/bin/bash"]

FROM base AS runtime

RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir . highspy

COPY examples ./examples

CMD ["/bin/bash"]
