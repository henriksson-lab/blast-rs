//! connect/ncbi_connector: This is generally not for the public use. It is to be used by CONNECTOR developers only.
//!
//! The original's connectors have a table of functions, which a connection copies and other connectors can replace; here they are
//! implementations of a trait. A connection has one connector, which can have another one inside.
use super::ncbi_core::*;
use super::ncbi_types::*;
use crate::corelib::string;

/// Standard set of connector methods to handle a connection
pub trait CConnector: Send {
    /// Get the name of the connector
    fn get_type(&self) -> string;
    /// Get the human readable connector's description
    fn descr(&self) -> Option<string>;
    /// Open connection.  Used to setup all related data structures, but not necessarily has to actually open the data channel.
    fn open(&mut self, timeout: Option<STimeout>) -> EIO_Status;
    /// Wait until either read or write is available
    fn wait(&mut self, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status;
    /// The passed "*n_written" is always 0
    fn write(&mut self, buf: &[u8], n_written: &mut usize, timeout: Option<STimeout>) -> EIO_Status;
    /// Flush yet unwritten output data, if any. None: there is no such method
    fn flush(&mut self, _timeout: Option<STimeout>) -> Option<EIO_Status> {
        None
    }
    /// The passed "*n_read" is always 0
    fn read(&mut self, buf: &mut [u8], n_read: &mut usize, timeout: Option<STimeout>) -> EIO_Status;
    /// Obtain last I/O completion code from the transport level (connector).
    fn status(&self, direction: EIO_Event) -> EIO_Status;
    /// Close data link (if any) and cleanup related data structures.
    fn close(&mut self, timeout: Option<STimeout>) -> EIO_Status;
    /// The timeout for calls with the default one
    fn default_timeout(&self) -> Option<STimeout>;
}

pub type CONNECTOR<'a> = Box<dyn CConnector + 'a>;
