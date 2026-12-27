//! The error of the processing API.

use std::fmt;

use crate::deck::NjoyError;
use crate::prustpro::PreproError;

/// An error of the processing API ([`crate::flow`]).
///
/// Make the errors that name an operation with [`FlowError::setting`],
/// [`FlowError::pipeline`], [`FlowError::njoy`], [`FlowError::prepro`] and
/// [`FlowError::hook`]: they also fill the deprecated `step` field.
#[derive(Debug)]
pub enum FlowError {
    /// A setting of an operation has a bad value.
    Setting {
        /// The operation (for example `Broaden`).
        operation: String,
        /// Deprecated: the old name of `operation` (the same text).
        #[deprecated(note = "use operation")]
        step: String,
        /// What is wrong.
        message: String,
    },
    /// The operations are in an order that does not work, or an operation does not fit
    /// the data that it gets. Found before any module runs.
    Pipeline {
        /// The position of the operation in the pipeline (1 is the first).
        position: usize,
        /// The operation.
        operation: String,
        /// Deprecated: the old name of `operation` (the same text).
        #[deprecated(note = "use operation")]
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
        /// The position of the operation in the pipeline (1 is the first).
        position: usize,
        /// The operation.
        operation: String,
        /// Deprecated: the old name of `operation` (the same text).
        #[deprecated(note = "use operation")]
        step: String,
        /// The error of the module, with its listing.
        error: Box<NjoyError>,
    },
    /// A PREPRO module stopped with an error.
    Prepro {
        /// The position of the operation in the pipeline (1 is the first).
        position: usize,
        /// The operation.
        operation: String,
        /// Deprecated: the old name of `operation` (the same text).
        #[deprecated(note = "use operation")]
        step: String,
        /// The error of the PREPRO program, with its listing.
        error: Box<PreproError>,
    },
    /// A hook (or the function of a `Tap` operation) returned an error. The run
    /// stopped there.
    Hook {
        /// The position of the operation in the pipeline (1 is the first).
        position: usize,
        /// The operation.
        operation: String,
        /// Deprecated: the old name of `operation` (the same text).
        #[deprecated(note = "use operation")]
        step: String,
        /// The error of the hook.
        error: Box<dyn std::error::Error + Send + Sync>,
    },
}

impl fmt::Display for FlowError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FlowError::Setting { operation, message, .. } => write!(f, "{}: {}", operation, message),
            FlowError::Pipeline { position, operation, message, .. } => {
                write!(f, "operation {} ({}): {}", position, operation, message)
            }
            FlowError::Format(m) => write!(f, "format: {}", m),
            FlowError::Data(m) => write!(f, "data: {}", m),
            FlowError::Io(e) => write!(f, "{}", e),
            FlowError::Njoy { position, operation, error, .. } => {
                write!(f, "operation {} ({}): {}", position, operation, error)
            }
            FlowError::Prepro { position, operation, error, .. } => {
                write!(f, "operation {} ({}): {}", position, operation, error)
            }
            FlowError::Hook { position, operation, error, .. } => {
                write!(f, "operation {} ({}): hook: {}", position, operation, error)
            }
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

#[allow(deprecated)] // fills the old `step` field
impl FlowError {
    /// A [`FlowError::Setting`].
    pub fn setting(operation: impl Into<String>, message: impl Into<String>) -> FlowError {
        let operation = operation.into();
        FlowError::Setting { step: operation.clone(), operation, message: message.into() }
    }

    /// A [`FlowError::Pipeline`].
    pub fn pipeline(position: usize, operation: impl Into<String>, message: impl Into<String>) -> FlowError {
        let operation = operation.into();
        FlowError::Pipeline { position, step: operation.clone(), operation, message: message.into() }
    }

    /// A [`FlowError::Njoy`].
    pub fn njoy(position: usize, operation: impl Into<String>, error: NjoyError) -> FlowError {
        let operation = operation.into();
        FlowError::Njoy { position, step: operation.clone(), operation, error: Box::new(error) }
    }

    /// A [`FlowError::Prepro`].
    pub fn prepro(position: usize, operation: impl Into<String>, error: PreproError) -> FlowError {
        let operation = operation.into();
        FlowError::Prepro { position, step: operation.clone(), operation, error: Box::new(error) }
    }

    /// A [`FlowError::Hook`].
    pub fn hook(
        position: usize,
        operation: impl Into<String>,
        error: Box<dyn std::error::Error + Send + Sync>,
    ) -> FlowError {
        let operation = operation.into();
        FlowError::Hook { position, step: operation.clone(), operation, error }
    }

    /// The operation that the error names, if any.
    pub fn operation(&self) -> Option<&str> {
        match self {
            FlowError::Setting { operation, .. }
            | FlowError::Pipeline { operation, .. }
            | FlowError::Njoy { operation, .. }
            | FlowError::Prepro { operation, .. }
            | FlowError::Hook { operation, .. } => Some(operation),
            _ => None,
        }
    }

    /// The position of the operation in the pipeline (1 is the first), if
    /// the error has one.
    pub fn position(&self) -> Option<usize> {
        match self {
            FlowError::Pipeline { position, .. }
            | FlowError::Njoy { position, .. }
            | FlowError::Prepro { position, .. }
            | FlowError::Hook { position, .. } => Some(*position),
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
