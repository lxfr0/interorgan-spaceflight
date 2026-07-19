# Phase 11 reproducibility stub -- NOT yet a working build. See README
# "Status" for what's real vs. placeholder in this repo. A real image
# needs: pinned versions matching requirements.txt, an R layer for any
# R-based cross-checks, and a non-root user. Do not treat this as
# validated until it's actually been built and run end to end.
FROM python:3.12-slim

WORKDIR /app
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

CMD ["python", "workflows/run_pipeline.py", "--phase", "all"]
