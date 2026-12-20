//! The error of the processing API.

use std::fmt;

use crate::deck::NjoyError;
use crate::prustpro::PreproError;

/// An error of the processing API ([`crate::flow`]).
#[derive(Debug)]
pub enum FlowError {
    /// A setting of a step has a bad value.
    Setting {
        /// The step (for example `Broaden`).
        step: String,
        /// What is wrong.
        message: String,
    },
    /// The steps are in an order that does not work, or a step does not fit
    /// the data that it gets. Found before any module runs.
    Pipeline {
        /// The position of the step in the pipeline (1 is the first).
        position: usize,
        /// The step.
        step: String,
        /// What is wrong.
        message: String,
    },
    /// A data file format is not known, or it cannot hold the data.
    Format(String),
    /// The data does not have what the operation needs (for example a file
    /// with two materials where one is needed).
    Data(String),
    /// A file could not be read or written.
    Io(std::io::Error),
    /// An NJOY module stopped with an error.
    Njoy {
        /// The position of the step in the pipeline (1 is the first).
        position: usize,
        /// The step.
        step: String,
        /// The error of the module, with its listing.
        error: Box<NjoyError>,
    },
    /// A PREPRO module stopped with an error.
    Prepro {
        /// The position of the step in the pipeline (1 is the first).
        position: usize,
        /// The step.
        step: String,
        /// The error of the PREPRO program, with its listing.
        error: Box<PreproError>,
    },
    /// A hook (or the function of a `Tap` step) returned an error. The run
    /// stopped there.
    Hook {
        /// The position of the step in the pipeline (1 is the first).
        position: usize,
        /// The step.
        step: String,
        /// The error of the hook.
        error: Box<dyn std::error::Error + Send + Sync>,
    },
}

impl fmt::Display for FlowError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FlowError::Setting { step, message } => write!(f, "{}: {}", step, message),
            FlowError::Pipeline { position, step, message } => write!(f, "operation {} ({}): {}", position, step, message),
            FlowError::Format(m) => write!(f, "format: {}", m),
            FlowError::Data(m) => write!(f, "data: {}", m),
            FlowError::Io(e) => write!(f, "{}", e),
            FlowError::Njoy { position, step, error } => write!(f, "operation {} ({}): {}", position, step, error),
            FlowError::Prepro { position, step, error } => write!(f, "operation {} ({}): {}", position, step, error),
            FlowError::Hook { position, step, error } => write!(f, "operation {} ({}): hook: {}", position, step, error),
        }
    }
}

impl std::error::Error for FlowError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            FlowError::Io(e) => Some(e),
            FlowError::Njoy { error, .. } => Some(error.as_ref()),
            FlowError::Prepro { error, .. } => Some(error.as_ref()),
            FlowError::Hook { error, .. } => Some(error.as_ref()),
            _ => None,
        }
    }
}

impl From<std::io::Error> for FlowError {
    fn from(e: std::io::Error) -> FlowError {
        FlowError::Io(e)
    }
}

/// A short result type.
pub type Result<T, E = FlowError> = std::result::Result<T, E>;
