//! objects/seqfeat/Genetic_code: looks up the parts of a genetic code. The original remembers what it found.
use super::*;
use crate::corelib::string;

static EMPTY: string = string::new();

impl CGenetic_code {
    /// The first name.
    pub fn get_name(&self) -> &string {
        self.0.iter().find_map(|e| if let CGenetic_code_C_E::e_Name(x) = e { Some(x) } else { None }).unwrap_or(&EMPTY)
    }

    /// 255 if there is none.
    pub fn get_id(&self) -> i32 {
        self.0.iter().find_map(|e| if let CGenetic_code_C_E::e_Id(x) = e { Some(*x) } else { None }).unwrap_or(255)
    }

    pub fn set_id(&mut self, i_new_gen_code: i32) {
        let mut b_any_set = false;
        for e in &mut self.0 {
            if let CGenetic_code_C_E::e_Id(x) = e {
                *x = i_new_gen_code;
                b_any_set = true;
            }
        }
        if !b_any_set {
            self.0.push(CGenetic_code_C_E::e_Id(i_new_gen_code));
        }
    }

    pub fn get_ncbieaa(&self) -> &string {
        self.0.iter().find_map(|e| if let CGenetic_code_C_E::e_Ncbieaa(x) = e { Some(x) } else { None }).unwrap_or(&EMPTY)
    }

    /// The last one, unlike the others.
    pub fn get_sncbieaa(&self) -> &string {
        self.0.iter().rev().find_map(|e| if let CGenetic_code_C_E::e_Sncbieaa(x) = e { Some(x) } else { None }).unwrap_or(&EMPTY)
    }
}
