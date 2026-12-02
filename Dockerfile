# Reproducible environment for the Influenza-Host-Response pipeline.
#
#   docker build -t influenza-host-response .
#   docker run --rm -v "$PWD/results:/app/results" -v "$PWD/data:/app/data" influenza-host-response
#
# The container downloads GSE161731 from GEO at run time (internet required)
# and writes tables/figures/report to the mounted results/ folder.
FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

COPY requirements.txt .
RUN pip install --upgrade pip && pip install -r requirements.txt

COPY src/ src/
COPY run_pipeline.py .
COPY notebooks/ notebooks/
COPY docs/ docs/

CMD ["python", "run_pipeline.py"]
