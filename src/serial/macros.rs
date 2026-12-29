//! What datatool generates in the original: the types of an ASN.1 specification.

/// Field type of a member: `opt` and `def` members remember whether they were set.
#[macro_export]
macro_rules! ASN_FIELD {
    (req, $t:ty) => { $t };
    ($p:ident, $t:ty) => { Option<$t> };
}

/// Value of a member that the stream did not have.
#[macro_export]
macro_rules! ASN_MISSING {
    (req, $i:ident, $name:literal, $class:literal) => {
        return Err($i.throw_error($crate::serial::CSerialException::eMissingValue, format!("member {} expected in {}", $name, $class)))
    };
    ($p:ident, $i:ident, $name:literal, $class:literal) => { None };
}

#[macro_export]
macro_rules! ASN_WRITE_MEMBER {
    (req, $o:ident, $f:expr, $name:literal, $index:expr, $t:ty, $c:ty) => {
        $o.begin_class_member($name, $index, &<$c as $crate::serial::AsnCodec<$t>>::TYPE);
        <$c as $crate::serial::AsnCodec<$t>>::write($o, &$f)?;
        $o.end_class_member();
    };
    ($p:ident, $o:ident, $f:expr, $name:literal, $index:expr, $t:ty, $c:ty) => {
        if let Some(v) = &$f {
            $o.begin_class_member($name, $index, &<$c as $crate::serial::AsnCodec<$t>>::TYPE);
            <$c as $crate::serial::AsnCodec<$t>>::write($o, v)?;
            $o.end_class_member();
        }
    };
    (def($d:expr), $o:ident, $f:expr, $name:literal, $index:expr, $t:ty, $c:ty) => {
        if $f.is_some() || O::WRITING_DEFAULT_VALUES_ENFORCED {
            $o.begin_class_member($name, $index, &<$c as $crate::serial::AsnCodec<$t>>::TYPE);
            <$c as $crate::serial::AsnCodec<$t>>::write($o, &$f.clone().unwrap_or($d))?;
            $o.end_class_member();
        }
    };
}

/// SEQUENCE (`false`) or SET (`true`).
#[macro_export]
macro_rules! ASN_CLASS {
    ($n:ident, $asn:literal $(of $module:literal)?, $random:literal { $([$p:ident $(($g:ident $d:expr))?] $f:ident $name:literal: $t:ty => $c:ty,)* $(+ $xf:ident: $xt:ty,)* }) => {
        #[derive(Debug, Clone, Default, PartialEq)]
        pub struct $n {
            $(pub $f: $crate::ASN_FIELD!($p, $t),)*
            $(
                /// Added by hand in the original's class; never read or written
                pub $xf: $xt,
            )*
        }

        impl $n {
            $($(
                /// The specification's default if it was not set.
                pub fn $g(&self) -> $t {
                    self.$f.clone().unwrap_or($d)
                }
            )?)*
        }

        impl $crate::serial::CSerialObject for $n {
            const NAME: &'static str = $asn;
            $(const MODULE: &'static str = $module;)?
            const TYPE: $crate::serial::CTypeInfo = $crate::serial::CTypeInfo::new($asn, $crate::serial::eTypeFamilyClass);

            fn read_object<I: $crate::serial::CObjectIStream>(i: &mut I) -> Result<Self, $crate::serial::CException> {
                const NAMES: &[&str] = &[$($name),*];
                #[allow(non_camel_case_types, unused)]
                enum Index { $($f),* }
                $(#[allow(unused_mut)] let mut $f: Option<$t> = None;)*
                i.begin_class($random)?;
                #[allow(unused_mut)]
                let mut pos = 0;
                while let Some(index) = i.begin_class_member(NAMES, pos)? {
                    $(if index == Index::$f as usize {
                        $f = Some(<$c as $crate::serial::AsnCodec<$t>>::read(i)?);
                    })*
                    if !$random {
                        pos = index + 1;
                    }
                    i.end_class_member()?;
                }
                i.end_class()?;
                Ok($n {
                    $($f: match $f {
                        Some(v) => v.into(),
                        None => $crate::ASN_MISSING!($p, i, $name, $asn),
                    },)*
                    $($xf: Default::default(),)*
                })
            }

            fn write_object<O: $crate::serial::CObjectOStream>(&self, o: &mut O) -> Result<(), $crate::serial::CException> {
                #[allow(non_camel_case_types, unused)]
                enum Index { $($f),* }
                o.begin_class($asn, $random);
                $($crate::ASN_WRITE_MEMBER!($p $(($d))?, o, self.$f, $name, Index::$f as usize, $t, $c);)*
                o.end_class();
                Ok(())
            }
        }
    };
}

#[macro_export]
macro_rules! ASN_CHOICE {
    ($n:ident, $e:ident, $asn:literal $(of $module:literal)? { $($v:ident $name:literal: $t:ty => $c:ty,)* }) => {
        /// `E_Choice`: which variant there is, without its value.
        #[derive(Debug, Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
        #[repr(i32)]
        pub enum $e {
            #[default]
            e_not_set,
            $($v,)*
        }

        impl $e {
            /// `SelectionName()`
            pub fn selection_name(self) -> &'static str {
                match self {
                    $e::e_not_set => "not set",
                    $($e::$v => $name,)*
                }
            }
        }

        #[derive(Debug, Clone, Default, PartialEq)]
        pub enum $n {
            #[default]
            e_not_set,
            $($v($t),)*
        }

        impl $n {
            /// `Which()`
            pub fn which(&self) -> $e {
                match self {
                    $n::e_not_set => $e::e_not_set,
                    $($n::$v(_) => $e::$v,)*
                }
            }
        }

        impl $crate::serial::CSerialObject for $n {
            const NAME: &'static str = $asn;
            $(const MODULE: &'static str = $module;)?
            const TYPE: $crate::serial::CTypeInfo = $crate::serial::CTypeInfo::new($asn, $crate::serial::eTypeFamilyChoice);

            fn read_object<I: $crate::serial::CObjectIStream>(i: &mut I) -> Result<Self, $crate::serial::CException> {
                const NAMES: &[&str] = &[$($name),*];
                #[allow(non_camel_case_types)]
                enum Index { $($v),* }
                let index = i.begin_choice_variant(NAMES)?;
                let mut r = $n::e_not_set;
                $(if index == Index::$v as usize {
                    r = $n::$v(<$c as $crate::serial::AsnCodec<$t>>::read(i)?);
                })*
                i.end_choice_variant()?;
                Ok(r)
            }

            fn write_object<O: $crate::serial::CObjectOStream>(&self, o: &mut O) -> Result<(), $crate::serial::CException> {
                if !matches!(self, $n::e_not_set) {
                    o.begin_choice($asn);
                }
                match self {
                    $n::e_not_set => {
                        return Err($crate::corelib::ncbiexpt::CException::new(
                            file!(), line!(), "CSerialException", $crate::serial::CSerialException::eInvalidData,
                            concat!("cannot write unset choice ", $asn).into(),
                        ))
                    }
                    $($n::$v(x) => {
                        o.begin_choice_variant($name, self.which() as usize - 1, &<$c as $crate::serial::AsnCodec<$t>>::TYPE);
                        <$c as $crate::serial::AsnCodec<$t>>::write(o, x)?;
                    })*
                }
                o.end_choice_variant();
                o.end_choice();
                Ok(())
            }
        }
    };
}

/// A type that only gives another one a name; the original wraps it in a class as well.
/// With a message, an empty one is an error in both directions.
#[macro_export]
macro_rules! ASN_ALIAS {
    ($n:ident, $asn:literal $(of $module:literal)?, $t:ty => $c:ty $(, $empty:literal)?) => {
        #[derive(Debug, Clone, Default, PartialEq)]
        pub struct $n(pub $t);

        impl ::std::ops::Deref for $n {
            type Target = $t;
            fn deref(&self) -> &$t {
                &self.0
            }
        }

        impl ::std::ops::DerefMut for $n {
            fn deref_mut(&mut self) -> &mut $t {
                &mut self.0
            }
        }

        impl $crate::serial::CSerialObject for $n {
            const NAME: &'static str = $asn;
            $(const MODULE: &'static str = $module;)?
            const TYPE: $crate::serial::CTypeInfo = $crate::serial::CTypeInfo::alias($asn, &<$c as $crate::serial::AsnCodec<$t>>::TYPE);

            fn read_object<I: $crate::serial::CObjectIStream>(i: &mut I) -> Result<Self, $crate::serial::CException> {
                let r = $n(<$c as $crate::serial::AsnCodec<$t>>::read(i)?);
                $(if r.0.is_empty() {
                    $crate::NCBI_THROW!(CSerialException, eInvalidData, $empty);
                })?
                Ok(r)
            }

            fn write_object<O: $crate::serial::CObjectOStream>(&self, o: &mut O) -> Result<(), $crate::serial::CException> {
                $(if self.0.is_empty() {
                    $crate::NCBI_THROW!(CSerialException, eInvalidData, $empty);
                })?
                o.begin_named_type($asn);
                <$c as $crate::serial::AsnCodec<$t>>::write(o, &self.0)?;
                o.end_named_type();
                Ok(())
            }
        }
    };
}

/// ENUMERATED, or an INTEGER with named values (`true`). Values of a nested one belong to its class.
#[macro_export]
macro_rules! ASN_ENUM {
    ($n:ident, $vals:ident, $asn:literal, $int:literal { $($v:ident = $x:literal $name:literal,)* }) => {
        pub type $n = i32;
        $(pub const $v: $n = $x;)*
        $crate::ASN_ENUM!(@values $vals, $asn, $int, $($name, $x,)*);
    };
    ($n:ident, $vals:ident, $asn:literal, $int:literal in $owner:ident { $($v:ident = $x:literal $name:literal,)* }) => {
        pub type $n = i32;
        impl $owner {
            $(pub const $v: $n = $x;)*
        }
        $crate::ASN_ENUM!(@values $vals, $asn, $int, $($name, $x,)*);
    };
    (@values $vals:ident, $asn:literal, $int:literal, $($name:literal, $x:literal,)*) => {
        pub struct $vals;
        impl $crate::serial::CEnumeratedTypeValues for $vals {
            const NAME: &'static str = $asn;
            const IS_INTEGER: bool = $int;
            const VALUES: &'static [(&'static str, i32)] = &[$(($name, $x)),*];
        }
    };
}
