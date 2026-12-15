//! A table held in memory (`Frame`) and what the commands do with one:
//! select, sort, group, join.
//!
//! A column holds values of one kind, found from its cells when a table
//! is read ([`infer_column`]): whole numbers, numbers, truth values or
//! text; an empty cell is a value of its own that holds nothing. There
//! is one order and one equality of values ([`Value`], [`Key`]), and
//! every operation says in which order its rows come: none depends on
//! how large the table is or on how a hash falls.

mod column;
mod float_fmt;
mod group;
mod infer;
mod join;
mod number;
mod sort;
mod table;
mod value;

pub use column::Column;
pub use float_fmt::{format_float, round_digits};
pub use group::Groups;
pub use infer::infer_column;
pub use join::{join, JoinKind};
pub use number::Number;
pub use sort::SortKey;
pub use table::Frame;
pub use value::{Key, Value};
