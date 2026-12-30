//! algo/blast/api/blast_node: runs parts of the queries in threads of their own (`-mt_mode 1`), and writes the results
//! in the order of the queries.
//!
//! In the original a node is a `CThread`, and messages have a pointer to it. Here it is an `Arc`, and `main` runs in a
//! Rust thread. The time in the message that a chunk is completed (severity Info, normally not shown) is in seconds, not as
//! `CTimeSpan::AsSmartString`.
use super::blast_aux::CBlastAppDiagHandler;
use super::blast_exception::CBlastException;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstreamRef, CNcbiOstream};
use ncbi_toolkit::corelib::ncbithr::CThread;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::util::line_reader::{CStreamLineReader, EEOLStyle, ILineReader};
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::{BTreeMap, VecDeque};
use std::sync::atomic::{AtomicI32, Ordering::SeqCst};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Instant;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EMsgType {
    eRunRequest,
    ePostResult,
    eErrorExit,
    ePostLog,
}
use EMsgType::*;

/// Wrapper class for messages between blast nodes and master node
#[derive(Clone)]
pub struct CBlastNodeMsg {
    m_MsgType: EMsgType,
    m_Obj: Arc<dyn CBlastNode>,
}

impl CBlastNodeMsg {
    pub fn get_msg_type(&self) -> EMsgType {
        self.m_MsgType
    }
    pub fn get_msg_body(&self) -> &Arc<dyn CBlastNode> {
        &self.m_Obj
    }
}

/// `CConditionVariable` with its mutex. The master looks for messages before it waits, and the original's nodes signal
/// without the mutex it waits with. So that no signal between the two is lost, this one remembers it.
#[derive(Default)]
pub struct CNewEvent {
    m_Signaled: Mutex<bool>,
    m_Cond: Condvar,
}

impl CNewEvent {
    fn signal_some(&self) {
        *self.m_Signaled.lock().unwrap_or_else(|e| e.into_inner()) = true;
        self.m_Cond.notify_one();
    }

    fn wait_for_signal(&self) {
        let mut signaled = self.m_Cond.wait_while(self.m_Signaled.lock().unwrap_or_else(|e| e.into_inner()), |s| !*s).unwrap_or_else(|e| e.into_inner());
        *signaled = false;
    }
}

pub struct CBlastNodeMailbox {
    m_NodeNum: i32,
    m_Notify: Arc<CNewEvent>,
    m_MsgQueue: Mutex<VecDeque<CBlastNodeMsg>>,
}

impl CBlastNodeMailbox {
    pub fn new(node_num: i32, notify: Arc<CNewEvent>) -> Arc<Self> {
        Arc::new(CBlastNodeMailbox { m_NodeNum: node_num, m_Notify: notify, m_MsgQueue: Mutex::default() })
    }

    pub fn send_msg(&self, msg: CBlastNodeMsg) {
        self.m_MsgQueue.lock().unwrap_or_else(|e| e.into_inner()).push_back(msg);
        self.m_Notify.signal_some();
    }

    pub fn read_msg(&self) -> Option<CBlastNodeMsg> {
        self.m_MsgQueue.lock().unwrap_or_else(|e| e.into_inner()).pop_front()
    }

    pub fn unread_msg(&self, msg: CBlastNodeMsg) {
        self.m_MsgQueue.lock().unwrap_or_else(|e| e.into_inner()).push_front(msg);
    }

    pub fn get_num_msgs(&self) -> i32 {
        self.m_MsgQueue.lock().unwrap_or_else(|e| e.into_inner()).len() as i32
    }

    pub fn get_node_num(&self) -> i32 {
        self.m_NodeNum
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EState {
    eInitialized,
    eRunning,
    eError,
    eDone,
}
use EState::*;

fn s_unregister_data_loader(dbloader_prefix: &[u8]) {
    let om = CObjectManager::get_instance();
    let mut loader_names = Vec::new();
    om.get_registered_names(&mut loader_names);
    for loader_name in &loader_names {
        if loader_name.windows(dbloader_prefix.len()).any(|w| w == dbloader_prefix) {
            // it may be in use still
            let _ = om.revoke_data_loader(loader_name);
        }
    }
}

/// The members of `CBlastNode`
pub struct CBlastNodeData {
    m_NodeNum: i32,
    m_Args: Arc<CArgs>,
    m_Bah: Arc<CBlastAppDiagHandler>,
    m_NumOfQueries: i32,
    m_NodeIdStr: string,
    m_Mailbox: Option<Arc<CBlastNodeMailbox>>,
    m_State: Mutex<EState>,
    m_Status: AtomicI32,
    m_QueriesLength: AtomicI32,
    m_DataLoaderPrefix: Mutex<string>,
}

impl CBlastNodeData {
    pub fn new(node_num: i32, args: Arc<CArgs>, bah: Arc<CBlastAppDiagHandler>, query_index: i32, num_queries: i32, mailbox: Option<Arc<CBlastNodeMailbox>>) -> Self {
        CBlastNodeData {
            m_NodeNum: node_num,
            m_Args: args,
            m_Bah: bah,
            m_NumOfQueries: num_queries,
            m_NodeIdStr: format!("Query {}-{}", query_index, query_index + num_queries - 1).into_bytes(),
            m_Mailbox: mailbox,
            m_State: Mutex::new(eInitialized),
            m_Status: AtomicI32::new(0),
            m_QueriesLength: AtomicI32::new(0),
            m_DataLoaderPrefix: Mutex::default(),
        }
    }
}

impl Drop for CBlastNodeData {
    fn drop(&mut self) {
        let prefix = self.m_DataLoaderPrefix.get_mut().unwrap();
        if !prefix.is_empty() {
            s_unregister_data_loader(prefix);
        }
    }
}

pub trait CBlastNode: Send + Sync {
    fn data(&self) -> &CBlastNodeData;

    /// Writes the results. Returns the status, or -1 if the node isn't done.
    fn get_blast_results(&self, os: &CNcbiOstream) -> i32;

    /// `Main`: the search, in a thread of its own
    fn main(self: Arc<Self>);

    fn get_node_num(&self) -> i32 {
        self.data().m_NodeNum
    }
    fn get_state(&self) -> EState {
        *self.data().m_State.lock().unwrap_or_else(|e| e.into_inner())
    }
    fn get_status(&self) -> i32 {
        self.data().m_Status.load(SeqCst)
    }
    fn get_args(&self) -> &Arc<CArgs> {
        &self.data().m_Args
    }
    fn get_diag_handler(&self) -> &CBlastAppDiagHandler {
        &self.data().m_Bah
    }
    fn get_node_id_str(&self) -> &string {
        &self.data().m_NodeIdStr
    }
    fn get_num_of_queries(&self) -> i32 {
        self.data().m_NumOfQueries
    }
    fn get_queries_length(&self) -> i32 {
        self.data().m_QueriesLength.load(SeqCst)
    }

    fn set_state(&self, state: EState) {
        *self.data().m_State.lock().unwrap_or_else(|e| e.into_inner()) = state;
    }
    fn set_status(&self, status: i32) {
        self.data().m_Status.store(status, SeqCst);
    }
    fn set_queries_length(&self, l: i32) {
        self.data().m_QueriesLength.store(l, SeqCst);
    }

    fn set_data_loader_prefix(&self) {
        let t_id = CThread::get_self();
        if t_id != 0 {
            *self.data().m_DataLoaderPrefix.lock().unwrap_or_else(|e| e.into_inner()) = format!("BLASTDB_THREAD{t_id}_").into_bytes();
        }
    }
}

/// `CBlastNode::SendMsg` of `node`, about itself
pub fn send_msg(node: Arc<dyn CBlastNode>, msg_type: EMsgType) {
    if let Some(mailbox) = node.data().m_Mailbox.clone() {
        mailbox.send_msg(CBlastNodeMsg { m_MsgType: msg_type, m_Obj: node });
    }
}

pub struct CBlastMasterNode {
    m_OutputStream: CNcbiOstream,
    m_MaxNumThreads: i32,
    m_MaxNumNodes: i32,
    m_StopWatch: Instant,
    m_PostOffice: BTreeMap<i32, Arc<CBlastNodeMailbox>>,
    m_RegisteredNodes: BTreeMap<i32, Arc<dyn CBlastNode>>,
    /// Start times
    m_ActiveNodes: BTreeMap<i32, f64>,
    /// none: runs
    m_FormatQueue: BTreeMap<i32, Option<CBlastNodeMsg>>,
    m_NewEvent: Arc<CNewEvent>,
    m_NumErrStatus: i32,
    m_NumQueries: i32,
    m_QueriesLength: i64,
}

impl CBlastMasterNode {
    pub fn new(out_stream: CNcbiOstream, num_threads: i32) -> Self {
        CBlastMasterNode {
            m_OutputStream: out_stream,
            m_MaxNumThreads: num_threads,
            m_MaxNumNodes: num_threads + 2,
            m_StopWatch: Instant::now(),
            m_PostOffice: BTreeMap::new(),
            m_RegisteredNodes: BTreeMap::new(),
            m_ActiveNodes: BTreeMap::new(),
            m_FormatQueue: BTreeMap::new(),
            m_NewEvent: Arc::default(),
            m_NumErrStatus: 0,
            m_NumQueries: 0,
            m_QueriesLength: 0,
        }
    }

    pub fn get_num_nodes(&self) -> i32 {
        self.m_RegisteredNodes.len() as i32
    }
    pub fn shutdown(&mut self) {
        self.m_MaxNumNodes = -1;
    }
    pub fn is_active(&self) -> bool {
        !(self.m_MaxNumNodes < 0 && self.m_RegisteredNodes.is_empty())
    }
    pub fn get_buzzer(&self) -> Arc<CNewEvent> {
        self.m_NewEvent.clone()
    }
    pub fn get_num_of_queries(&self) -> i32 {
        self.m_NumQueries
    }
    pub fn get_queries_length(&self) -> i64 {
        self.m_QueriesLength
    }
    pub fn get_num_err_status(&self) -> i32 {
        self.m_NumErrStatus
    }

    fn x_wait_for_new_event(&self) {
        self.m_NewEvent.wait_for_signal();
    }

    pub fn register_node(&mut self, node: Arc<dyn CBlastNode>, mailbox: Arc<CBlastNodeMailbox>) -> Result<(), CException> {
        if mailbox.get_node_num() != node.get_node_num() {
            NCBI_THROW!(CBlastException, eCoreBlastError, "Invalid mailbox node number");
        }
        let node_num = node.get_node_num();
        if self.m_PostOffice.contains_key(&node_num) || self.m_RegisteredNodes.contains_key(&node_num) {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Duplicate chunk num");
        }
        self.m_PostOffice.insert(node_num, mailbox);
        self.m_RegisteredNodes.insert(node_num, node);
        Ok(())
    }

    /// Handles the messages, and formats what is ready. False if there is nothing left to do.
    pub fn processing(&mut self) -> Result<bool, CException> {
        let post_office: Vec<_> = self.m_PostOffice.iter().map(|(n, mailbox)| (*n, mailbox.clone())).collect();
        for (chunk_num, mailbox) in post_office {
            let Some(msg) = mailbox.read_msg() else {
                continue;
            };
            match msg.get_msg_type() {
                eRunRequest => {
                    if (self.m_ActiveNodes.len() as i32) < self.m_MaxNumThreads {
                        let n = msg.get_msg_body().clone();
                        let id_str = n.get_node_id_str().clone();
                        let start_time = self.m_StopWatch.elapsed().as_secs_f64();
                        std::thread::spawn(move || {
                            CThread::x_initialize_thread_id();
                            n.main()
                        });
                        self.m_ActiveNodes.insert(chunk_num, start_time);
                        self.m_FormatQueue.insert(chunk_num, None);
                        log_post(eDiag_Info, &STR!("Starting Chunk # ", chunk_num.to_string(), " ", id_str));
                    } else {
                        mailbox.unread_msg(msg);
                        self.format_results()?;
                        if self.is_full() {
                            self.x_wait_for_new_event();
                        }
                        return Ok(true);
                    }
                }
                ePostResult | eErrorExit => {
                    self.m_FormatQueue.insert(chunk_num, Some(msg));
                    let diff = self.m_StopWatch.elapsed().as_secs_f64() - self.m_ActiveNodes.remove(&chunk_num).unwrap_or(0.0);
                    log_post(eDiag_Info, format!("Chunk #{chunk_num} completed in {diff:.3} s").as_bytes());
                }
                ePostLog => {}
            }
        }
        self.format_results()?;
        Ok(self.is_active())
    }

    /// Writes the results of the first chunks up to one that isn't done.
    pub fn format_results(&mut self) -> Result<(), CException> {
        while let Some(entry) = self.m_FormatQueue.first_entry() {
            let Some(msg) = entry.get().clone() else {
                break;
            };
            let n = msg.get_msg_body();
            let node_num = n.get_node_num();
            match msg.get_msg_type() {
                ePostResult => {
                    n.get_blast_results(&self.m_OutputStream);
                }
                eErrorExit => {
                    self.m_NumErrStatus += 1;
                    err_post(eDiag_Error, format!("Chunk # {node_num} exit with error ({})", n.get_status()).as_bytes());
                }
                _ => NCBI_THROW!(CBlastException, eCoreBlastError, "Invalid msg type"),
            }
            self.m_NumQueries += n.get_num_of_queries();
            self.m_QueriesLength += n.get_queries_length() as i64;
            self.m_PostOffice.remove(&node_num);
            self.m_RegisteredNodes.remove(&node_num);
            entry.remove();
        }
        Ok(())
    }

    pub fn is_full(&self) -> bool {
        let mut in_buffer = self.m_MaxNumThreads;
        if let (Some((rr, _)), Some((ra, _))) = (self.m_RegisteredNodes.last_key_value(), self.m_ActiveNodes.last_key_value()) {
            in_buffer = rr - ra;
        }
        self.m_ActiveNodes.len() as i32 + in_buffer >= self.m_MaxNumNodes
    }
}

/// A digit or '|' among the first 33 characters
fn s_is_seq_id(line: &[u8]) -> bool {
    const kMainAccSize: usize = 32;
    line[..line.len().min(kMainAccSize + 1)].iter().any(|c| b"0123456789|".contains(c))
}

/// Reads the queries in parts for the nodes, as text.
pub struct CBlastNodeInputReader {
    m_Reader: CStreamLineReader,
    m_QueryBatchSize: i32,
    m_EstAvgQueryLength: i32,
    m_QueryCount: i32,
}

impl CBlastNodeInputReader {
    pub fn new(is: impl Into<CNcbiIstreamRef>, batch_size: i32, est_avg_len: i32) -> Self {
        CBlastNodeInputReader { m_Reader: CStreamLineReader::new(is, EEOLStyle::eEOL_unknown), m_QueryBatchSize: batch_size, m_EstAvgQueryLength: est_avg_len, m_QueryCount: 0 }
    }

    pub fn at_eof(&mut self) -> bool {
        self.m_Reader.at_eof()
    }

    /// Returns the number of queries, and sets the number of the first one, from 1.
    pub fn get_query_batch(&mut self, queries: &mut string, query_no: &mut i32) -> i32 {
        let mut ss = string::new();
        let mut q_size = 0i32;
        let mut q_count = 0;
        queries.clear();
        *query_no = -1;

        while !self.m_Reader.at_eof() {
            self.m_Reader.advance();
            let line = self.m_Reader.get_current_line();
            let start = line.iter().position(|c| !matches!(c, b' ' | b'\t'..=b'\r')).unwrap_or(line.len());
            let line = &line[start..];
            if line.is_empty() {
                continue;
            }
            let c = line[0];
            if c == b'!' || c == b'#' || c == b';' {
                continue;
            }
            let is_id = s_is_seq_id(line);
            if is_id || c == b'>' {
                if q_size >= self.m_QueryBatchSize {
                    self.m_Reader.unget_line();
                    break;
                }
                q_count += 1;
            }
            if c != b'>' {
                q_size = q_size.wrapping_add(if is_id { self.m_EstAvgQueryLength } else { line.len() as i32 });
            }
            ss.extend_from_slice(line);
            ss.push(b'\n');
        }
        if q_count > 0 {
            *queries = ss;
            *query_no = self.m_QueryCount + 1;
            self.m_QueryCount += q_count;
        }
        q_count
    }
}
