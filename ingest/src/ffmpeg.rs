use std::{
    io::{BufRead, BufReader, Read},
    process::{Child, ChildStdout, Command, Stdio},
    thread,
    time::{Duration, Instant, SystemTime},
};

use anyhow::{anyhow, Context};
use tracing::warn;

use crate::{Frame, PixelFormat, StreamSource};

#[derive(Debug)]
pub struct FfmpegStream {
    url: String,
    width: u32,
    height: u32,
    fps: f32,
    child: Option<Child>,
    stdout: Option<BufReader<ChildStdout>>,
    frame_interval: Duration,
    last_emit: Instant,
}

impl FfmpegStream {
    pub fn new(url: String, resize: Option<(u32, u32)>, fps: f32) -> anyhow::Result<Self> {
        let (mut width, mut height) = probe_dimensions(&url)?;
        if let Some((w, h)) = resize {
            width = w;
            height = h;
        }
        let mut stream = Self {
            url,
            width,
            height,
            fps,
            child: None,
            stdout: None,
            frame_interval: Duration::from_secs_f32(1.0 / fps.max(1.0)),
            last_emit: Instant::now(),
        };
        stream.spawn_ffmpeg()?;
        Ok(stream)
    }

    fn spawn_ffmpeg(&mut self) -> anyhow::Result<()> {
        let size = format!("{}x{}", self.width, self.height);
        let vf = format!("scale={}:{}", self.width, self.height);
        let mut cmd = Command::new("ffmpeg");
        cmd.args([
            "-rtsp_transport",
            "tcp",
            "-fflags",
            "nobuffer",
            "-flags",
            "low_delay",
            "-i",
            &self.url,
            "-vf",
            &vf,
            "-r",
            &self.fps.to_string(),
            "-f",
            "rawvideo",
            "-pix_fmt",
            "rgb24",
            "-s",
            &size,
            "pipe:1",
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::null());

        let mut child = cmd.spawn().context("failed to spawn ffmpeg")?;
        let out = child
            .stdout
            .take()
            .ok_or_else(|| anyhow!("missing ffmpeg stdout"))?;
        self.stdout = Some(BufReader::new(out));
        self.child = Some(child);
        Ok(())
    }

    fn reconnect(&mut self) -> anyhow::Result<()> {
        warn!("reconnecting ffmpeg stream");
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
        self.stdout = None;
        thread::sleep(Duration::from_millis(500));
        self.spawn_ffmpeg()
    }
}

impl StreamSource for FfmpegStream {
    fn next_frame(&mut self) -> anyhow::Result<Frame> {
        let elapsed = self.last_emit.elapsed();
        if elapsed < self.frame_interval {
            thread::sleep(self.frame_interval - elapsed);
        }
        let frame_bytes = (self.width * self.height * 3) as usize;
        let mut buf = vec![0u8; frame_bytes];
        let reader = self
            .stdout
            .as_mut()
            .ok_or_else(|| anyhow!("ffmpeg stdout not initialized"))?;
        if reader.read_exact(&mut buf).is_err() {
            self.reconnect()?;
            let reader2 = self
                .stdout
                .as_mut()
                .ok_or_else(|| anyhow!("ffmpeg stdout missing after reconnect"))?;
            reader2
                .read_exact(&mut buf)
                .context("cannot read frame after reconnect")?;
        }
        self.last_emit = Instant::now();
        Ok(Frame {
            ts: SystemTime::now(),
            width: self.width,
            height: self.height,
            data: buf,
            format: PixelFormat::Rgb24,
        })
    }
}

fn probe_dimensions(url: &str) -> anyhow::Result<(u32, u32)> {
    let mut child = Command::new("ffprobe")
        .args([
            "-v",
            "error",
            "-select_streams",
            "v:0",
            "-show_entries",
            "stream=width,height",
            "-of",
            "csv=s=x:p=0",
            url,
        ])
        .stdout(Stdio::piped())
        .spawn()
        .context("failed to launch ffprobe")?;
    let stdout = child
        .stdout
        .take()
        .ok_or_else(|| anyhow!("ffprobe stdout unavailable"))?;
    let mut reader = BufReader::new(stdout);
    let mut line = String::new();
    reader.read_line(&mut line)?;
    let _ = child.wait();
    let parts: Vec<&str> = line.trim().split('x').collect();
    if parts.len() != 2 {
        return Err(anyhow!(
            "ffprobe returned invalid dimensions: {}",
            line.trim()
        ));
    }
    let w: u32 = parts[0].parse()?;
    let h: u32 = parts[1].parse()?;
    Ok((w, h))
}
