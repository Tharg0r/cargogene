#[derive(Clone, Copy)]
pub struct Limits {
    pub header_bytes: usize,
    pub total_header_bytes: usize,
    pub records: usize,
    pub source_bytes: u64,
    pub item_bytes: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            header_bytes: 64 * 1024,
            total_header_bytes: 32 * 1024 * 1024,
            records: 500_000,
            source_bytes: 128 * 1024 * 1024 * 1024,
            item_bytes: 128 * 1024 * 1024,
        }
    }
}
