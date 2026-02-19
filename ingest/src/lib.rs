mod ffmpeg;
#[cfg(feature = "ingest_opencv")]
mod opencv_ingest;

use std::time::SystemTime;

pub use ffmpeg::FfmpegStream;
#[cfg(feature = "ingest_opencv")]
pub use opencv_ingest::OpenCvStream;

#[derive(Debug, Clone, Copy)]
pub enum PixelFormat {
    Rgb24,
    Bgr24,
}

#[derive(Debug, Clone)]
pub struct Frame {
    pub ts: SystemTime,
    pub width: u32,
    pub height: u32,
    pub data: Vec<u8>,
    pub format: PixelFormat,
}

pub trait StreamSource {
    fn next_frame(&mut self) -> anyhow::Result<Frame>;
}
