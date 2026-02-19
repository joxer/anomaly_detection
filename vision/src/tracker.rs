use std::collections::HashSet;

use crate::{iou, BBox, Detection};

#[derive(Debug, Clone)]
pub struct Track {
    pub id: u64,
    pub bbox: BBox,
    pub age: u32,
    pub hits: u32,
    pub missed: u32,
}

#[derive(Debug, Clone)]
pub struct IouTracker {
    pub iou_threshold: f32,
    pub max_missed: u32,
    pub next_id: u64,
    pub tracks: Vec<Track>,
}

impl IouTracker {
    pub fn new(iou_threshold: f32, max_missed: u32) -> Self {
        Self {
            iou_threshold,
            max_missed,
            next_id: 1,
            tracks: Vec::new(),
        }
    }

    pub fn update(&mut self, detections: &[Detection]) -> Vec<Track> {
        let mut used_det = HashSet::new();
        for track in &mut self.tracks {
            let mut best_iou = 0.0f32;
            let mut best_idx = None;
            for (idx, det) in detections.iter().enumerate() {
                if used_det.contains(&idx) {
                    continue;
                }
                let v = iou(&track.bbox, &det.bbox);
                if v > best_iou {
                    best_iou = v;
                    best_idx = Some(idx);
                }
            }
            if let Some(di) = best_idx {
                if best_iou >= self.iou_threshold {
                    track.bbox = detections[di].bbox;
                    track.hits += 1;
                    track.missed = 0;
                    used_det.insert(di);
                } else {
                    track.missed += 1;
                }
            } else {
                track.missed += 1;
            }
            track.age += 1;
        }

        self.tracks.retain(|t| t.missed <= self.max_missed);

        for (idx, det) in detections.iter().enumerate() {
            if !used_det.contains(&idx) {
                self.tracks.push(Track {
                    id: self.next_id,
                    bbox: det.bbox,
                    age: 1,
                    hits: 1,
                    missed: 0,
                });
                self.next_id += 1;
            }
        }
        self.tracks.clone()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tracker_association() {
        let mut t = IouTracker::new(0.3, 2);
        let d1 = vec![Detection {
            bbox: BBox {
                x1: 0.0,
                y1: 0.0,
                x2: 10.0,
                y2: 10.0,
            },
            confidence: 0.9,
            class_id: 14,
        }];
        let out1 = t.update(&d1);
        let id = out1[0].id;
        let d2 = vec![Detection {
            bbox: BBox {
                x1: 1.0,
                y1: 1.0,
                x2: 11.0,
                y2: 11.0,
            },
            confidence: 0.9,
            class_id: 14,
        }];
        let out2 = t.update(&d2);
        assert_eq!(out2[0].id, id);
    }
}
