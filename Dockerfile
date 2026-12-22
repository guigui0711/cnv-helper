FROM python:3.12-slim

WORKDIR /app
COPY server.py start.sh ./
COPY scripts ./scripts
COPY static ./static

RUN chmod +x start.sh && mkdir -p /data

ENV HOST=0.0.0.0 \
    PORT=3000 \
    DATA_DIR=/data \
    AUTO_SYNC_HOURS=24

EXPOSE 3000
CMD ["bash", "start.sh"]
