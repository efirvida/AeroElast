use thiserror::Error;

#[derive(Debug, Error)]
pub enum MeshError {
    #[error("Duplicate node ID {0}")]
    DuplicateNodeId(u64),

    #[error("Duplicate element ID {0}")]
    DuplicateElementId(u64),

    #[error("HDF5 error: {0}")]
    Hdf5(String),
}
