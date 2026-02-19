# tapo-bird-counter

Pipeline Rust realtime per conteggio uccelli su stream RTSP (TP-Link Tapo C200) con YOLO ONNX, tracking leggero e line crossing.

## Struttura workspace

- `tapo-bird-counter` (bin): orchestrazione, CLI, inferenza, logging, metriche
- `ingest` (lib): ingest RTSP/video via FFmpeg (default) o OpenCV (feature)
- `vision` (lib): preprocess, postprocess, NMS, tracker, line crossing

## Prerequisiti

### macOS (arm64/x86_64)

```bash
brew install ffmpeg
# opzionale OpenCV se usi --features ingest_opencv
brew install opencv
```

ONNX Runtime: con `ort` e feature `load-dynamic` serve `libonnxruntime` disponibile a runtime (es. install locale + `DYLD_LIBRARY_PATH`).

### Raspberry Pi (Linux aarch64/armv7)

```bash
sudo apt update
sudo apt install -y ffmpeg pkg-config libssl-dev
```

Note performance:
- usare `--resize-width 640 --resize-height 360`
- ridurre `--fps` (es. 5-8)
- modello ONNX più piccolo (n/s)

## RTSP Tapo C200

Nella Tapo App:
1. abilita RTSP/ONVIF
2. crea account camera dedicato
3. URL tipico:

```text
rtsp://USER:PASSWORD@IP_ADDRESS:554/stream1
```

Passa credenziali via `--rtsp-url` o env `RTSP_URL`.

## Modelli ONNX

- COCO generale: imposta `bird_class_id=14`.
- Custom detector bird: configura `bird_class_id` in `configs/example.toml`.

Default path: `./models/yolo_birds.onnx`.

## Esempi uso

```bash
cargo run -p tapo-bird-counter -- \
  --rtsp-url "$RTSP_URL" \
  --fps 8 \
  --resize-width 640 --resize-height 360 \
  --model-path ./models/yolo_birds.onnx \
  --line "0.1,0.5,0.9,0.5" \
  --direction any \
  --output-json ./events.jsonl
```

Replay locale:

```bash
cargo run -p tapo-bird-counter --features ingest_opencv -- \
  --input-video ./test.mp4 --fps 8 --model-path ./models/yolo_birds.onnx
```

Con metriche Prometheus:

```bash
cargo run -p tapo-bird-counter --features metrics_prometheus -- \
  --rtsp-url "$RTSP_URL" --http-metrics 0.0.0.0:9100
```

## Configurazione

Supporto `--config` in TOML/YAML. Override da CLI disponibile su tutti i principali parametri.

## Performance tuning

- **FPS**: riduci `--fps` per carico CPU.
- **Resize**: input inferiore riduce costo quadratico su CNN.
- **Threading**: usa `RUST_LOG=info` e monitora latenze.
- **Tracking**: IoU tracker leggero è economico ma meno robusto in occlusioni.

## Test e quality

```bash
cargo fmt --all
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace
```

## Cross compile Raspberry Pi (aarch64)

```bash
rustup target add aarch64-unknown-linux-gnu
cargo build -p tapo-bird-counter --release --target aarch64-unknown-linux-gnu
```

Per release binarie: prepara toolchain cross + librerie runtime (ffmpeg, onnxruntime) sul target.
