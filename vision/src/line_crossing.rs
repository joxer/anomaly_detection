use std::collections::HashMap;

use chrono::{DateTime, Utc};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Direction {
    Any,
    Forward,
    Backward,
}

#[derive(Debug, Clone)]
pub struct LineCounter {
    pub line: ((f32, f32), (f32, f32)),
    pub direction: Direction,
    pub cooldown_frames: u32,
    pub total: u64,
    last_side: HashMap<u64, f32>,
    last_counted_at: HashMap<u64, u64>,
    frame_idx: u64,
}

#[derive(Debug, Clone)]
pub struct CrossingEvent {
    pub track_id: u64,
    pub bbox: crate::BBox,
    pub confidence: f32,
    pub timestamp: DateTime<Utc>,
}

impl LineCounter {
    pub fn new(line: ((f32, f32), (f32, f32)), direction: Direction, cooldown_frames: u32) -> Self {
        Self {
            line,
            direction,
            cooldown_frames,
            total: 0,
            last_side: HashMap::new(),
            last_counted_at: HashMap::new(),
            frame_idx: 0,
        }
    }

    pub fn update_track(&mut self, track_id: u64, center: (f32, f32)) -> bool {
        self.frame_idx += 1;
        let side = signed_side(self.line, center);
        let prev = self.last_side.insert(track_id, side);
        let Some(prev_side) = prev else { return false };
        if prev_side.abs() < f32::EPSILON || side.abs() < f32::EPSILON {
            return false;
        }
        let crossed = (prev_side > 0.0 && side < 0.0) || (prev_side < 0.0 && side > 0.0);
        if !crossed {
            return false;
        }
        let forward = prev_side < side;
        let dir_ok = match self.direction {
            Direction::Any => true,
            Direction::Forward => forward,
            Direction::Backward => !forward,
        };
        if !dir_ok {
            return false;
        }
        let can_count = self
            .last_counted_at
            .get(&track_id)
            .map(|f| self.frame_idx.saturating_sub(*f) > self.cooldown_frames as u64)
            .unwrap_or(true);
        if can_count {
            self.total += 1;
            self.last_counted_at.insert(track_id, self.frame_idx);
            return true;
        }
        false
    }
}

fn signed_side(line: ((f32, f32), (f32, f32)), p: (f32, f32)) -> f32 {
    let (x1, y1) = line.0;
    let (x2, y2) = line.1;
    (x2 - x1) * (p.1 - y1) - (y2 - y1) * (p.0 - x1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_crossing_counts_once() {
        let mut c = LineCounter::new(((0.0, 0.5), (1.0, 0.5)), Direction::Any, 3);
        assert!(!c.update_track(1, (0.4, 0.4)));
        assert!(c.update_track(1, (0.4, 0.6)));
        assert!(!c.update_track(1, (0.4, 0.4)));
    }
}
