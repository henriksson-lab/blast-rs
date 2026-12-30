//! What datatool generates in the original: the types of an ASN.1 specification.

/// Field type of a member: `opt` and `def` members remember whether they were set.
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_FIELD {
    (req, $t:ty) => { $t };
    ($p:ident, $t:ty) => { Option<$t> };
}

/// `ExpectedMember()`: a member that the stream did not have must be one that can be left out.
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_EXPECTED {
    (req, $i:ident, $f:ident, $name:literal) => {
        if $f.is_none() {
            return Err($i.throw_error($crate::serial::CSerialException::eFormatError, concat!("member ", $name, " expected").into()));
        }
    };
    ($p:ident, $i:ident, $f:ident, $name:literal) => {};
}

/// `CMemberInfo::Optional()`
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_OPTIONAL {
    (req) => { false };
    ($p:ident) => { true };
}

/// The field for what was read
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_VALUE {
    (req, $f:ident) => { $f.expect("a member that was checked") };
    ($p:ident, $f:ident) => { $f };
}

/// `SetClassMember()`: a member that isn't set becomes set
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_SET_MEMBER {
    (req, $f:expr) => { &mut $f };
    ($p:ident, $f:expr) => { $f.get_or_insert_default() };
}

/// The value of a member if it is set
#[doc(hidden)]
#[macro_export]
macro_rules! ASN_MEMBER_IF_SET {
    (req, $f:expr) => { Some(&mut $f) };
    ($p:ident, $f:expr) => { $f.as_mut() };
}

#[doc(hidden)]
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
#[doc(hidden)]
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

            fn items() -> &'static [$crate::serial::CItemInfo] {
                const ITEMS: &[$crate::serial::CItemInfo] = &[$($crate::serial::CItemInfo { name: $name, type_info: <$c as $crate::serial::AsnCodec<$t>>::TYPE }),*];
                ITEMS
            }
        }

        impl $crate::serial::CSerialObject for $n {
            const NAME: &'static str = $asn;
            $(const MODULE: &'static str = $module;)?
            const TYPE: $crate::serial::CTypeInfo = $crate::serial::CTypeInfo::with_items($asn, $crate::serial::eTypeFamilyClass, $n::items);

            fn read_object<I: $crate::serial::CObjectIStream>(i: &mut I) -> Result<Self, $crate::serial::CException> {
                const NAMES: &[&str] = &[$($name),*];
                #[allow(non_camel_case_types, unused)]
                enum Index { $($f),* }
                // the member that is read, for errors
                let mut member = None;
                let mut read = || {
                $(#[allow(unused_mut)] let mut $f: Option<$t> = None;)*
                i.begin_class($asn, $random)?;
                #[allow(unused_mut)]
                let mut pos = 0;
                member = Some("");
                while let Some(index) = i.begin_class_member(NAMES, $n::items, pos)? {
                    member = Some(NAMES[index]);
                    if index > pos && !$random {
                        $(if (Index::$f as usize) < index {
                            $crate::ASN_EXPECTED!($p, i, $f, $name);
                        })*
                    }
                    $(if index == Index::$f as usize && !(const { $crate::ASN_OPTIONAL!($p) && <$c as $crate::serial::AsnCodec<$t>>::TYPE.is_pointer() } && i.is_null_pointer()?) {
                        let depth = i.get_stack_depth();
                        $f = match <$c as $crate::serial::AsnCodec<$t>>::read(i) {
                            Ok(v) => Some(v),
                            Err(e) => {
                                $crate::serial::missing_value(e, &<$c as $crate::serial::AsnCodec<$t>>::TYPE, $crate::ASN_OPTIONAL!($p), $name)?;
                                i.unwind(depth);
                                None
                            }
                        };
                    })*
                    if !$random {
                        pos = index + 1;
                    }
                    i.end_class_member()?;
                }
                member = None;
                $($crate::ASN_EXPECTED!($p, i, $f, $name);)*
                i.end_class()?;
                Ok($n {
                    $($f: $crate::ASN_VALUE!($p, $f),)*
                    $($xf: Default::default(),)*
                })
                };
                read().map_err(|e: $crate::serial::CException| e.class_frame(member, $asn))
            }

            fn write_object<O: $crate::serial::CObjectOStream>(&self, o: &mut O) -> Result<(), $crate::serial::CException> {
                #[allow(non_camel_case_types, unused)]
                enum Index { $($f),* }
                o.begin_class($asn, $random);
                $($crate::ASN_WRITE_MEMBER!($p $(($d))?, o, self.$f, $name, Index::$f as usize, $t, $c);)*
                o.end_class();
                Ok(())
            }

            fn find_object_field(field: &[u8]) -> bool {
                if field.is_empty() {
                    return true;
                }
                let (name, _next) = $crate::serial::objectinfo::split_field(field);
                $(if name == $name.as_bytes() {
                    return <$c as $crate::serial::AsnCodec<$t>>::find_field(_next);
                })*
                $crate::serial::objectinfo::has_user_fields::<$n>()
            }

            fn set_object_field(&mut self, field: &[u8], value: $crate::serial::objectinfo::EPrimitiveValue) -> Result<(), $crate::serial::CException> {
                if field.is_empty() {
                    return $crate::serial::objectinfo::set_class_value(value);
                }
                let (name, _next) = $crate::serial::objectinfo::split_field(field);
                $(if name == $name.as_bytes() {
                    return <$c as $crate::serial::AsnCodec<$t>>::set_field($crate::ASN_SET_MEMBER!($p, self.$f), _next, value);
                })*
                $crate::serial::objectinfo::set_user_field(self, name, value)
            }

            fn iterate_objects(&mut self, f: &mut dyn FnMut(&mut dyn ::std::any::Any)) {
                f(self);
                $(if let Some(v) = $crate::ASN_MEMBER_IF_SET!($p, self.$f) {
                    <$c as $crate::serial::AsnCodec<$t>>::iterate(v, f);
                })*
            }
        }
    };
}

#[doc(hidden)]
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

            fn items() -> &'static [$crate::serial::CItemInfo] {
                const ITEMS: &[$crate::serial::CItemInfo] = &[$($crate::serial::CItemInfo { name: $name, type_info: <$c as $crate::serial::AsnCodec<$t>>::TYPE }),*];
                ITEMS
            }
        }

        impl $crate::serial::CSerialObject for $n {
            const NAME: &'static str = $asn;
            $(const MODULE: &'static str = $module;)?
            const TYPE: $crate::serial::CTypeInfo = $crate::serial::CTypeInfo::with_items($asn, $crate::serial::eTypeFamilyChoice, $n::items);

            fn read_object<I: $crate::serial::CObjectIStream>(i: &mut I) -> Result<Self, $crate::serial::CException> {
                const NAMES: &[&str] = &[$($name),*];
                #[allow(non_camel_case_types)]
                enum Index { $($v),* }
                // the variant that is read, for errors
                let mut variant = None;
                let mut read = || {
                i.begin_choice($asn)?;
                variant = Some("");
                let index = i.begin_choice_variant(NAMES, $n::items)?;
                variant = Some(NAMES[index]);
                let mut r = $n::e_not_set;
                $(if index == Index::$v as usize {
                    r = $n::$v(<$c as $crate::serial::AsnCodec<$t>>::read(i)?);
                })*
                i.end_choice_variant()?;
                variant = None;
                i.end_choice()?;
                Ok(r)
                };
                read().map_err(|e: $crate::serial::CException| e.choice_frame(variant, $asn))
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

            fn find_object_field(field: &[u8]) -> bool {
                if field.is_empty() {
                    return true;
                }
                let (name, next) = $crate::serial::objectinfo::split_field(field);
                $(if name == $name.as_bytes() {
                    return <$c as $crate::serial::AsnCodec<$t>>::find_field(next);
                })*
                false
            }

            fn set_object_field(&mut self, field: &[u8], value: $crate::serial::objectinfo::EPrimitiveValue) -> Result<(), $crate::serial::CException> {
                if field.is_empty() {
                    return $crate::serial::objectinfo::set_class_value(value);
                }
                let (name, next) = $crate::serial::objectinfo::split_field(field);
                $(if name == $name.as_bytes() {
                    if self.which() != $e::$v {
                        *self = $n::$v(Default::default());
                    }
                    if let $n::$v(x) = self {
                        return <$c as $crate::serial::AsnCodec<$t>>::set_field(x, next, value);
                    }
                })*
                Ok(())
            }

            fn iterate_objects(&mut self, f: &mut dyn FnMut(&mut dyn ::std::any::Any)) {
                f(self);
                match self {
                    $n::e_not_set => {}
                    $($n::$v(x) => <$c as $crate::serial::AsnCodec<$t>>::iterate(x, f),)*
                }
            }
        }
    };
}

/// A type that only gives another one a name; the original wraps it in a class as well.
/// With a message, an empty one is an error in both directions.
#[doc(hidden)]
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
                let mut read = || {
                    i.begin_named_type($asn)?;
                    let r = $n(<$c as $crate::serial::AsnCodec<$t>>::read(i)?);
                    i.end_named_type()?;
                    Ok(r)
                };
                let r = read().map_err(|e: $crate::serial::CException| e.frame($crate::serial::frames::eFrameAlias($asn)))?;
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

            // a named container is a class with one member without a name

            fn find_object_field(field: &[u8]) -> bool {
                if matches!(<$c as $crate::serial::AsnCodec<$t>>::TYPE.family, $crate::serial::eTypeFamilyContainer) {
                    if field.is_empty() {
                        return true;
                    }
                    let (name, next) = $crate::serial::objectinfo::split_field(field);
                    return name.is_empty() && <$c as $crate::serial::AsnCodec<$t>>::find_field(next);
                }
                <$c as $crate::serial::AsnCodec<$t>>::find_field(field)
            }

            fn set_object_field(&mut self, field: &[u8], value: $crate::serial::objectinfo::EPrimitiveValue) -> Result<(), $crate::serial::CException> {
                if matches!(<$c as $crate::serial::AsnCodec<$t>>::TYPE.family, $crate::serial::eTypeFamilyContainer) {
                    if field.is_empty() {
                        return $crate::serial::objectinfo::set_class_value(value);
                    }
                    return <$c as $crate::serial::AsnCodec<$t>>::set_field(&mut self.0, $crate::serial::objectinfo::split_field(field).1, value);
                }
                <$c as $crate::serial::AsnCodec<$t>>::set_field(&mut self.0, field, value)
            }

            fn iterate_objects(&mut self, f: &mut dyn FnMut(&mut dyn ::std::any::Any)) {
                f(self);
                <$c as $crate::serial::AsnCodec<$t>>::iterate(&mut self.0, f);
            }
        }
    };
}

/// ENUMERATED, or an INTEGER with named values (`true`). Values of a nested one belong to its class.
#[doc(hidden)]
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
