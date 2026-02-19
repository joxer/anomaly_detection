use std::{fs::OpenOptions, io::Write, path::PathBuf};

#[cfg(feature = "metrics_prometheus")]
use std::sync::{Arc, Mutex};

use anyhow::Context;
use chrono::Timelike;
use clap::Parser;
#[cfg(feature = "ingest_opencv")]
use ingest::OpenCvStream;
use ingest::{FfmpegStream, StreamSource};
use ort::{session::Session, value::TensorRef};
use serde::{Deserialize, Serialize};
use tracing::info;
#[cfg(feature = "metrics_prometheus")]
use tracing::warn;
use vision::{
    line_crossing::{Direction, LineCounter},
    postprocess::{nms, parse_yolo},
    preprocess::letterbox_rgb_to_nchw_f32,
    tracker::IouTracker,
    BBox,
};

#[derive(Parser, Debug)]
struct Cli {
    #[arg(long)]
    config: Option<PathBuf>,
    #[arg(long)]
    rtsp_url: Option<String>,
    #[arg(long)]
    input_video: Option<String>,
    #[arg(long, default_value_t = 8.0)]
    fps: f32,
    #[arg(long)]
    resize_width: Option<u32>,
    #[arg(long)]
    resize_height: Option<u32>,
    #[arg(long, default_value = "./models/yolo_birds.onnx")]
    model_path: PathBuf,
    #[arg(long, default_value_t = 0.35)]
    conf_thres: f32,
    #[arg(long, default_value_t = 0.45)]
    iou_thres: f32,
    #[arg(long, default_value = "0.1,0.5,0.9,0.5")]
    line: String,
    #[arg(long, default_value = "any")]
    direction: String,
    #[arg(long, default_value = "auto")]
    daylight: String,
    #[arg(long)]
    lat: Option<f64>,
    #[arg(long)]
    lon: Option<f64>,
    #[arg(long)]
    output_json: Option<PathBuf>,
    #[cfg(feature = "metrics_prometheus")]
    #[arg(long)]
    http_metrics: Option<String>,
}

#[derive(Debug, Deserialize, Default)]
struct FileConfig {
    bird_class_id: Option<i64>,
}

#[derive(Debug, Serialize)]
struct EventLog {
    timestamp: chrono::DateTime<chrono::Utc>,
    track_id: u64,
    bbox: [f32; 4],
    confidence: f32,
    time_of_day: String,
}

#[derive(Debug, Clone, Copy)]
enum TimeOfDay {
    Day,
    Dusk,
    Night,
}

impl TimeOfDay {
    fn as_str(self) -> &'static str {
        match self {
            TimeOfDay::Day => "day",
            TimeOfDay::Dusk => "dusk",
            TimeOfDay::Night => "night",
        }
    }
}

fn parse_line(line: &str) -> anyhow::Result<((f32, f32), (f32, f32))> {
    let nums: Vec<f32> = line
        .split(',')
        .map(str::trim)
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    if nums.len() != 4 {
        anyhow::bail!("line must contain 4 comma separated floats");
    }
    Ok(((nums[0], nums[1]), (nums[2], nums[3])))
}

fn direction_from(s: &str) -> Direction {
    match s {
        "forward" => Direction::Forward,
        "backward" => Direction::Backward,
        _ => Direction::Any,
    }
}

fn estimate_time_of_day_luma(avg_luma: f32, prev: TimeOfDay) -> TimeOfDay {
    match prev {
        TimeOfDay::Day if avg_luma < 0.38 => TimeOfDay::Dusk,
        TimeOfDay::Dusk if avg_luma > 0.55 => TimeOfDay::Day,
        TimeOfDay::Dusk if avg_luma < 0.2 => TimeOfDay::Night,
        TimeOfDay::Night if avg_luma > 0.3 => TimeOfDay::Dusk,
        _ => prev,
    }
}

fn avg_luma(data: &[u8]) -> f32 {
    if data.is_empty() {
        return 0.0;
    }
    let mut sum = 0f32;
    for pix in data.chunks_exact(3) {
        let y = 0.2126 * pix[0] as f32 + 0.7152 * pix[1] as f32 + 0.0722 * pix[2] as f32;
        sum += y / 255.0;
    }
    sum / (data.len() as f32 / 3.0)
}

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    tracing_subscriber::fmt().with_env_filter("info").init();
    let cli = Cli::parse();

    let file_cfg = if let Some(path) = &cli.config {
        let raw = std::fs::read_to_string(path)?;
        if path.extension().and_then(|v| v.to_str()) == Some("toml") {
            toml::from_str::<FileConfig>(&raw)?
        } else {
            serde_yaml::from_str::<FileConfig>(&raw)?
        }
    } else {
        FileConfig::default()
    };

    let line = parse_line(&cli.line)?;
    let mut counter = LineCounter::new(line, direction_from(&cli.direction), 12);
    let mut tracker = IouTracker::new(0.3, 8);

    let mut source: Box<dyn StreamSource> = if let Some(path) = &cli.input_video {
        #[cfg(feature = "ingest_opencv")]
        {
            Box::new(OpenCvStream::new(path)?)
        }
        #[cfg(not(feature = "ingest_opencv"))]
        {
            Box::new(FfmpegStream::new(
                path.clone(),
                cli.resize_width.zip(cli.resize_height),
                cli.fps,
            )?)
        }
    } else {
        let rtsp = cli
            .rtsp_url
            .or_else(|| std::env::var("RTSP_URL").ok())
            .context("missing --rtsp-url or RTSP_URL")?;
        Box::new(FfmpegStream::new(
            rtsp,
            cli.resize_width.zip(cli.resize_height),
            cli.fps,
        )?)
    };

    let bird_class = file_cfg.bird_class_id.unwrap_or(14);
    let mut time_of_day = TimeOfDay::Day;

    let mut model = Session::builder()?.commit_from_file(&cli.model_path)?;

    #[cfg(feature = "metrics_prometheus")]
    let metrics = init_metrics(cli.http_metrics.clone()).await?;

    let mut json_file = if let Some(path) = &cli.output_json {
        Some(OpenOptions::new().append(true).create(true).open(path)?)
    } else {
        None
    };

    let mut frames: u64 = 0;
    loop {
        let frame = source.next_frame()?;
        frames += 1;
        let (tensor, meta) =
            letterbox_rgb_to_nchw_f32(&frame.data, frame.width, frame.height, 640, 640);
        let raw_tensor = tensor.into_raw_vec();
        let input = TensorRef::from_array_view(([1_usize, 3, 640, 640], raw_tensor.as_slice()))?;
        let outputs = model.run(ort::inputs![input])?;
        let out = outputs[0].try_extract_array::<f32>()?;
        let shape = out.shape();
        let rows = *shape.get(shape.len().saturating_sub(2)).unwrap_or(&0);
        let cols = *shape.get(shape.len().saturating_sub(1)).unwrap_or(&0);
        let flat: Vec<f32> = out.iter().copied().collect();

        let scale = meta.scale;
        let pad_x = meta.pad_x as f32;
        let pad_y = meta.pad_y as f32;
        let mut dets = parse_yolo(&flat, rows, cols, cli.conf_thres, bird_class, |b| BBox {
            x1: ((b.x1 - pad_x) / scale).clamp(0.0, frame.width as f32),
            y1: ((b.y1 - pad_y) / scale).clamp(0.0, frame.height as f32),
            x2: ((b.x2 - pad_x) / scale).clamp(0.0, frame.width as f32),
            y2: ((b.y2 - pad_y) / scale).clamp(0.0, frame.height as f32),
        });
        dets = nms(dets, cli.iou_thres);

        let tracks = tracker.update(&dets);
        let luma = avg_luma(&frame.data);
        time_of_day = if cli.daylight == "sun" {
            day_from_sun(cli.lat, cli.lon).unwrap_or(time_of_day)
        } else {
            estimate_time_of_day_luma(luma, time_of_day)
        };

        for track in &tracks {
            let c = track.bbox.center();
            let crossed = counter.update_track(
                track.id,
                (c.0 / frame.width as f32, c.1 / frame.height as f32),
            );
            if crossed {
                let ev = EventLog {
                    timestamp: chrono::Utc::now(),
                    track_id: track.id,
                    bbox: [track.bbox.x1, track.bbox.y1, track.bbox.x2, track.bbox.y2],
                    confidence: 1.0,
                    time_of_day: time_of_day.as_str().to_string(),
                };
                if let Some(file) = json_file.as_mut() {
                    writeln!(file, "{}", serde_json::to_string(&ev)?)?;
                }
            }
        }

        info!(
            frames_processed = frames,
            detections = dets.len(),
            active_tracks = tracks.len(),
            birds_counted = counter.total,
            time_of_day = time_of_day.as_str(),
            "status"
        );

        #[cfg(feature = "metrics_prometheus")]
        metrics.update(
            frames as i64,
            dets.len() as i64,
            tracks.len() as i64,
            counter.total as i64,
            time_of_day.as_str(),
        );
    }
}

fn day_from_sun(lat: Option<f64>, lon: Option<f64>) -> Option<TimeOfDay> {
    let (Some(lat), Some(lon)) = (lat, lon) else {
        return None;
    };
    let now = chrono::Utc::now();
    let date = now.date_naive();
    let solar_day = sunrise::SolarDay::new(sunrise::Coordinates::new(lat, lon)?, date);
    let sunrise = solar_day.event_time(sunrise::SolarEvent::Sunrise);
    let sunset = solar_day.event_time(sunrise::SolarEvent::Sunset);
    let cur = now.time().num_seconds_from_midnight() as i64;
    if cur >= sunrise.time().num_seconds_from_midnight() as i64
        && cur <= sunset.time().num_seconds_from_midnight() as i64
    {
        Some(TimeOfDay::Day)
    } else {
        Some(TimeOfDay::Night)
    }
}

#[cfg(feature = "metrics_prometheus")]
struct MetricsState {
    frames: prometheus::IntGauge,
    detections: prometheus::IntGauge,
    tracks: prometheus::IntGauge,
    counted_total: prometheus::IntCounter,
    time_of_day: Arc<Mutex<String>>,
}

#[cfg(feature = "metrics_prometheus")]
impl MetricsState {
    fn update(&self, frames: i64, detections: i64, tracks: i64, counted: i64, tod: &str) {
        self.frames.set(frames);
        self.detections.set(detections);
        self.tracks.set(tracks);
        self.counted_total.inc_by(counted as u64);
        if let Ok(mut s) = self.time_of_day.lock() {
            *s = tod.to_string();
        }
    }
}

#[cfg(feature = "metrics_prometheus")]
async fn init_metrics(bind: Option<String>) -> anyhow::Result<MetricsState> {
    use axum::{routing::get, Router};
    use prometheus::{Encoder, IntCounter, IntGauge, Registry, TextEncoder};

    let registry = Registry::new();
    let frames = IntGauge::new("tapo_frames_processed", "frames processed")?;
    let detections = IntGauge::new("tapo_detections", "detections")?;
    let tracks = IntGauge::new("tapo_active_tracks", "active tracks")?;
    let counted_total = IntCounter::new("tapo_birds_counted_total", "counted birds total")?;
    registry.register(Box::new(frames.clone()))?;
    registry.register(Box::new(detections.clone()))?;
    registry.register(Box::new(tracks.clone()))?;
    registry.register(Box::new(counted_total.clone()))?;

    let reg = Arc::new(registry);
    let app = Router::new().route(
        "/metrics",
        get(move || {
            let reg = reg.clone();
            async move {
                let mut out = Vec::new();
                let enc = TextEncoder::new();
                if let Err(e) = enc.encode(&reg.gather(), &mut out) {
                    warn!(error = %e, "prometheus encode failed");
                }
                String::from_utf8_lossy(&out).to_string()
            }
        }),
    );
    if let Some(addr) = bind {
        let listener = tokio::net::TcpListener::bind(addr).await?;
        tokio::spawn(async move {
            let _ = axum::serve(listener, app).await;
        });
    }
    Ok(MetricsState {
        frames,
        detections,
        tracks,
        counted_total,
        time_of_day: Arc::new(Mutex::new(String::from("unknown"))),
    })
}
