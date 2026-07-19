use anyhow::Result;
use clap::Parser;
use papageno::cli::{run, Args};

fn main() -> Result<()> {
    run(Args::parse())
}
