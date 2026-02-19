use ndarray::Array4;

#[derive(Debug, Clone, Copy)]
pub struct LetterboxMeta {
    pub scale: f32,
    pub pad_x: u32,
    pub pad_y: u32,
}

pub fn letterbox_rgb_to_nchw_f32(
    data: &[u8],
    src_w: u32,
    src_h: u32,
    dst_w: u32,
    dst_h: u32,
) -> (Array4<f32>, LetterboxMeta) {
    let scale = (dst_w as f32 / src_w as f32).min(dst_h as f32 / src_h as f32);
    let new_w = (src_w as f32 * scale).round() as u32;
    let new_h = (src_h as f32 * scale).round() as u32;
    let pad_x = (dst_w - new_w) / 2;
    let pad_y = (dst_h - new_h) / 2;

    let mut out = vec![114u8; (dst_w * dst_h * 3) as usize];
    for y in 0..new_h {
        for x in 0..new_w {
            let sx = ((x as f32 / scale).floor() as u32).min(src_w.saturating_sub(1));
            let sy = ((y as f32 / scale).floor() as u32).min(src_h.saturating_sub(1));
            let sidx = ((sy * src_w + sx) * 3) as usize;
            let didx = (((y + pad_y) * dst_w + (x + pad_x)) * 3) as usize;
            out[didx..didx + 3].copy_from_slice(&data[sidx..sidx + 3]);
        }
    }

    let mut tensor = Array4::<f32>::zeros((1, 3, dst_h as usize, dst_w as usize));
    for y in 0..dst_h {
        for x in 0..dst_w {
            let idx = ((y * dst_w + x) * 3) as usize;
            tensor[[0, 0, y as usize, x as usize]] = out[idx] as f32 / 255.0;
            tensor[[0, 1, y as usize, x as usize]] = out[idx + 1] as f32 / 255.0;
            tensor[[0, 2, y as usize, x as usize]] = out[idx + 2] as f32 / 255.0;
        }
    }

    (
        tensor,
        LetterboxMeta {
            scale,
            pad_x,
            pad_y,
        },
    )
}
