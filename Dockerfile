# Author: Alexander Rahman
# Reviewer smoke-test image for the pinned Python environment and release layout.
FROM python:3.12-slim

WORKDIR /app
RUN apt-get update \
    && apt-get install --yes --no-install-recommends g++ \
    && rm -rf /var/lib/apt/lists/*
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

CMD ["python", "workflows/run_submission_analysis.py", "--check"]
