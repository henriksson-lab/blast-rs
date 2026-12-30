//! objects/blast/blastclient: the client for the service "blast4", which datatool generates in the original.
use super::blast_::*;
use crate::corelib::ncbiexpt::CException;
use crate::serial::rpcbase::CRPCClient;

pub struct CBlast4Client {
    base: CRPCClient<CBlast4_request, CBlast4_reply>,
}

impl Default for CBlast4Client {
    fn default() -> Self {
        CBlast4Client { base: CRPCClient::new("blast4") }
    }
}

impl core::ops::Deref for CBlast4Client {
    type Target = CRPCClient<CBlast4_request, CBlast4_reply>;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl core::ops::DerefMut for CBlast4Client {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

impl CBlast4Client {
    pub fn ask(&mut self, request: &CBlast4_request) -> Result<CBlast4_reply, CException> {
        self.base.ask(request)
    }
}
