//! corelib/ncbiapp and ncbireg: the running application and its configuration.
use super::string;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicPtr, Ordering};

/// `CNcbiRegistry`: section -> entry -> value. Section and entry names ignore case.
#[derive(Default)]
pub struct CNcbiRegistry {
    m_sections: BTreeMap<string, BTreeMap<string, string>>,
}

impl CNcbiRegistry {
    pub fn set(&mut self, section: &[u8], name: &[u8], value: &[u8]) {
        self.m_sections.entry(section.to_ascii_lowercase()).or_default().insert(name.to_ascii_lowercase(), value.to_vec());
    }

    /// Empty if missing.
    pub fn get(&self, section: &[u8], name: &[u8]) -> string {
        self.m_sections.get(&section.to_ascii_lowercase()).and_then(|s| s.get(&name.to_ascii_lowercase())).cloned().unwrap_or_default()
    }

    pub fn has_entry(&self, section: &[u8], name: &[u8]) -> bool {
        self.m_sections.get(&section.to_ascii_lowercase()).is_some_and(|s| s.contains_key(&name.to_ascii_lowercase()))
    }
}

/// `CNcbiApplicationAPI`
#[derive(Default)]
pub struct CNcbiApplicationAPI {
    pub m_config: CNcbiRegistry,
}

static m_Instance: AtomicPtr<CNcbiApplicationAPI> = AtomicPtr::new(std::ptr::null_mut());

impl CNcbiApplicationAPI {
    /// The running application; none when BLAST is used as a library.
    pub fn instance() -> Option<&'static CNcbiApplicationAPI> {
        unsafe { m_Instance.load(Ordering::Acquire).as_ref() }
    }

    /// Makes this the running application, for the rest of the process.
    pub fn set_instance(self) {
        m_Instance.store(Box::into_raw(Box::new(self)), Ordering::Release);
    }

    pub fn get_config(&self) -> &CNcbiRegistry {
        &self.m_config
    }
}
