//! connect/ncbi_socket_connector: Implement CONNECTOR for a network socket(based on the NCBI "SOCK").
//!
//! Left out: a connector that makes its own socket (`SOCK_CreateConnector[Ex]()`), which BLAST never uses.
use super::ncbi_connector::*;
use super::ncbi_core::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::corelib::string;

/// All internal data necessary to perform the (re)connect and I/O
struct SSockConnector {
    /// socket;  none if closed
    sock: Option<SOCK>,
    /// description: host and port
    host: string,
}

impl CConnector for SSockConnector {
    fn get_type(&self) -> string {
        g_kNcbiSockNameAbbr.into()
    }

    fn descr(&self) -> Option<string> {
        Some(self.host.clone())
    }

    fn open(&mut self, _timeout: Option<STimeout>) -> EIO_Status {
        if self.sock.is_none() { eIO_InvalidArg } else { eIO_Success }
    }

    fn wait(&mut self, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
        self.sock.as_mut().map_or(eIO_InvalidArg, |sock| sock_wait(sock, event, timeout))
    }

    fn write(&mut self, buf: &[u8], n_written: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        let Some(sock) = &mut self.sock else {
            return eIO_InvalidArg;
        };
        sock_set_timeout(sock, eIO_Write, timeout);
        sock_write(sock, buf, n_written, eIO_WritePlain)
    }

    fn read(&mut self, buf: &mut [u8], n_read: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        let Some(sock) = &mut self.sock else {
            return eIO_InvalidArg;
        };
        sock_set_timeout(sock, eIO_Read, timeout);
        sock_read(sock, buf, n_read, eIO_ReadPlain)
    }

    fn status(&self, dir: EIO_Event) -> EIO_Status {
        self.sock.as_ref().map_or(eIO_InvalidArg, |sock| sock_status(sock, dir))
    }

    fn close(&mut self, timeout: Option<STimeout>) -> EIO_Status {
        let Some(mut sock) = self.sock.take() else {
            return eIO_InvalidArg;
        };
        sock_set_timeout(&mut sock, eIO_Close, timeout);
        sock_close(sock)
    }

    fn default_timeout(&self) -> Option<STimeout> {
        None
    }
}

/// `SOCK_CreateConnectorOnTopEx()`: a connector on top of an open socket, which it owns; "hostport" is its description. Without a socket it
/// can't be opened.
pub fn sock_create_connector_on_top_ex(sock: Option<SOCK>, hostport: string) -> CONNECTOR<'static> {
    Box::new(SSockConnector { sock, host: hostport })
}
