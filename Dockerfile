FROM continuumio/miniconda3:latest

WORKDIR /app

# System deps
RUN apt-get update && apt-get install -y --no-install-recommends curl && rm -rf /var/lib/apt/lists/*

# RDKit via conda
RUN conda install -y -c conda-forge rdkit && conda clean -afy

# Python deps
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# App code
COPY biopharma_intelligence.py .
COPY countries.json .
COPY api.py .

# Environment
ENV OUTPUT_DIR=/app/output
ENV GEMINI_API_KEY="AIzaSyDlLgFR78BjzV6IxyKuLVA6gED_uKnBLqM"
ENV GEMINI_MODEL="gemini-2.5-flash"

RUN mkdir -p /app/output

EXPOSE 8002

HEALTHCHECK --interval=30s --timeout=30s --start-period=10s --retries=3 \
  CMD curl -f http://localhost:8002/health || exit 1

CMD ["python", "api.py"]
