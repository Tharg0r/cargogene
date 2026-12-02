//! Predicted aligned error from an AlphaFold model.

use crate::Limits;
use serde::Deserialize;

pub struct Pae {
    values: Vec<Vec<f32>>,
    maximum: f32,
}

#[derive(Debug, thiserror::Error)]
pub enum PaeError {
    #[error("{0}")]
    Json(#[from] serde_json::Error),
    #[error("The PAE matrix must contain one square array of nonnegative values.")]
    InvalidMatrix,
    #[error("The PAE matrix exceeds the size limit.")]
    Limit,
}

#[derive(Deserialize)]
struct Matrix {
    predicted_aligned_error: Vec<Vec<f32>>,
    max_predicted_aligned_error: Option<f32>,
}

impl Pae {
    pub fn parse(bytes: &[u8], limits: Limits) -> Result<Self, PaeError> {
        if bytes.len() > limits.pae_bytes {
            return Err(PaeError::Limit);
        }
        let matrix = match bytes.iter().find(|byte| !byte.is_ascii_whitespace()) {
            Some(b'[') => {
                let [matrix] = serde_json::from_slice(bytes)?;
                matrix
            }
            _ => serde_json::from_slice::<Matrix>(bytes)?,
        };
        let values = matrix.predicted_aligned_error;
        let count = values.len();
        if count > limits.pae_residues {
            return Err(PaeError::Limit);
        }
        if count == 0 || values.iter().any(|row| row.len() != count) {
            return Err(PaeError::InvalidMatrix);
        }
        let mut maximum = 0.0_f32;
        for &value in values.iter().flatten() {
            if !value.is_finite() || value < 0.0 {
                return Err(PaeError::InvalidMatrix);
            }
            maximum = maximum.max(value);
        }
        if let Some(declared) = matrix
            .max_predicted_aligned_error
            .filter(|value| value.is_finite())
        {
            maximum = maximum.max(declared);
        }
        Ok(Self { values, maximum })
    }

    pub fn size(&self) -> usize {
        self.values.len()
    }

    pub fn maximum(&self) -> f32 {
        self.maximum
    }

    pub fn get(&self, target: usize, aligned_on: usize) -> Option<f32> {
        self.values.get(target)?.get(aligned_on).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validates_shape_without_symmetrizing() {
        let bytes =
            br#"[{"predicted_aligned_error":[[0,8],[4,0]],"max_predicted_aligned_error":30}]"#;
        let pae = Pae::parse(bytes, Limits::default()).unwrap();
        assert_eq!(pae.get(0, 1), Some(8.0));
        assert_eq!(pae.get(1, 0), Some(4.0));
        assert_eq!(pae.maximum(), 30.0);
        assert!(Pae::parse(br#"{"predicted_aligned_error":[[0,2]]}"#, Limits::default()).is_err());
    }
}
