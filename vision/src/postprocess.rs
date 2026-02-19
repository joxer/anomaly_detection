use crate::{iou, BBox, Detection};

pub fn nms(mut dets: Vec<Detection>, iou_thres: f32) -> Vec<Detection> {
    dets.sort_by(|a, b| {
        b.confidence
            .partial_cmp(&a.confidence)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut selected = Vec::new();

    while let Some(current) = dets.first().cloned() {
        dets.remove(0);
        dets.retain(|d| iou(&current.bbox, &d.bbox) < iou_thres);
        selected.push(current);
    }
    selected
}

pub fn parse_yolo(
    output: &[f32],
    rows: usize,
    cols: usize,
    conf_thres: f32,
    class_id_bird: i64,
    scale_back: impl Fn(BBox) -> BBox,
) -> Vec<Detection> {
    let mut dets = Vec::new();
    for r in 0..rows {
        let base = r * cols;
        if cols < 6 {
            break;
        }
        let cx = output[base];
        let cy = output[base + 1];
        let w = output[base + 2];
        let h = output[base + 3];
        let obj = output[base + 4];
        let mut best_score = 0.0f32;
        let mut best_cls = 0i64;
        for ci in 5..cols {
            let s = output[base + ci] * obj;
            if s > best_score {
                best_score = s;
                best_cls = (ci - 5) as i64;
            }
        }
        if best_score >= conf_thres && best_cls == class_id_bird {
            let raw = BBox {
                x1: cx - w / 2.0,
                y1: cy - h / 2.0,
                x2: cx + w / 2.0,
                y2: cy + h / 2.0,
            };
            dets.push(Detection {
                bbox: scale_back(raw),
                confidence: best_score,
                class_id: best_cls,
            });
        }
    }
    dets
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_nms() {
        let dets = vec![
            Detection {
                bbox: BBox {
                    x1: 0.0,
                    y1: 0.0,
                    x2: 10.0,
                    y2: 10.0,
                },
                confidence: 0.9,
                class_id: 14,
            },
            Detection {
                bbox: BBox {
                    x1: 1.0,
                    y1: 1.0,
                    x2: 10.0,
                    y2: 10.0,
                },
                confidence: 0.8,
                class_id: 14,
            },
            Detection {
                bbox: BBox {
                    x1: 20.0,
                    y1: 20.0,
                    x2: 30.0,
                    y2: 30.0,
                },
                confidence: 0.7,
                class_id: 14,
            },
        ];
        let out = nms(dets, 0.5);
        assert_eq!(out.len(), 2);
    }
}
