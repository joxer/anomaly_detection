use std::time::SystemTime;

use anyhow::Context;
use opencv::{core, prelude::*, videoio};

use crate::{Frame, PixelFormat, StreamSource};

pub struct OpenCvStream {
    cap: videoio::VideoCapture,
}

impl OpenCvStream {
    pub fn new(url_or_file: &str) -> anyhow::Result<Self> {
        let cap = videoio::VideoCapture::from_file(url_or_file, videoio::CAP_ANY)
            .context("cannot create OpenCV VideoCapture")?;
        Ok(Self { cap })
    }
}

impl StreamSource for OpenCvStream {
    fn next_frame(&mut self) -> anyhow::Result<Frame> {
        let mut mat = core::Mat::default();
        self.cap.read(&mut mat)?;
        if mat.empty() {
            anyhow::bail!("empty frame from opencv stream");
        }
        let size = mat.size()?;
        let data = mat.data_bytes()?.to_vec();
        Ok(Frame {
            ts: SystemTime::now(),
            width: size.width as u32,
            height: size.height as u32,
            data,
            format: PixelFormat::Bgr24,
        })
    }
}
