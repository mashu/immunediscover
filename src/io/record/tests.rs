//! A run and its files, from the first name to the record.

use super::names::*;
use super::table::*;
use super::*;

fn arguments(words: &[&str]) -> Vec<String> {
    words.iter().map(|word| word.to_string()).collect()
}

/// A run of `command`, as [`start`] begins it.
fn a_run(command: &[&str]) -> Run {
    Run::new("1.0", &arguments(command), None, false)
}

pub(super) fn write(at: &Path, name: &str, content: &str) -> PathBuf {
    let path = at.join(name);
    std::fs::write(&path, content).unwrap();
    path
}

fn text(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap()
}

/// The names of the files of a folder.
pub(super) fn files(at: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(at)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

/// Write `content` as the result `name` of the run, as an
/// [`crate::io::compress::Output`] does: under its other name, and
/// handed to the run when it is complete.
fn writes(run: &mut Run, at: &Path, name: &str, content: &str) {
    let path = at.join(name);
    run.creates(&path).unwrap();
    let part = write(at, &format!("{name}.part"), content);
    run.finished.push(Finished {
        name: path.clone(),
        path,
        part,
    });
}

#[test]
fn options_beside_the_result_are_no_settings() {
    let arguments = arguments(&[
        "search",
        "exact",
        "reads.tsv.gz",
        "db.fasta",
        "out.tsv",
        "--log",
        "my.log",
        "-g",
        "V",
        "--no-plot",
        "--color=never",
        "--again",
        "--min-count",
        "5",
    ]);
    assert_eq!(
        settings(&arguments),
        [
            "search",
            "exact",
            "reads.tsv.gz",
            "db.fasta",
            "out.tsv",
            "-g",
            "V",
            "--min-count",
            "5"
        ]
    );
}

/// What a run reads is what the command names and what is opened,
/// and nothing else: a file that merely lies beside them, or is the
/// value of an option, is no input.
#[test]
fn the_inputs_of_a_run_are_the_files_it_names_or_opens() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let reads = write(at, "reads.tsv", "well\tdonor\n1\tD1\n");
    let genome = write(at, "genome.fa", ">chr1\nACGT\n");
    // Named on the command line as the value of an option, and
    // never read.
    let lying_by = write(at, "V", "not read by anything\n");
    let mut run = a_run(&["search", "exact", "reads.tsv", "out.tsv", "-g", "V"]);
    run.reads(&reads, std::fs::metadata(&reads).ok().as_ref(), true)
        .unwrap();
    run.opened(&genome, std::fs::metadata(&genome).ok().as_ref())
        .unwrap();
    // A second name of the same file is the same input.
    run.opened(
        &at.join("./reads.tsv"),
        std::fs::metadata(&reads).ok().as_ref(),
    )
    .unwrap();
    // What is not there is no input; the check of the inputs says so.
    run.reads(&at.join("missing.tsv"), None, true).unwrap();
    let names: Vec<&Path> = run
        .inputs
        .iter()
        .map(|input| input.name.as_path())
        .collect();
    assert_eq!(names, [reads.as_path(), genome.as_path()]);
    assert!(!run.inputs.iter().any(|input| input.name == lying_by));
    let read = run.read_by_the_run().unwrap();
    assert_eq!(
        read[&text_of(&reads)],
        Some(md5_of(&reads).unwrap()),
        "the checksum of the file as it is"
    );
    assert_eq!(read.len(), 2);
}

/// The files of a run are kept apart: what is read is not written,
/// and the log and the record are neither.
#[test]
fn no_file_of_a_run_is_two_things() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let reads = write(at, "reads.tsv.gz", "reads\n");
    let found = std::fs::metadata(&reads).unwrap();
    let said = |result: Result<()>| result.unwrap_err().to_string();

    // The result is the file that is read: by the name that is
    // written, which is not always the name that was given.
    let mut run = a_run(&[]);
    run.reads(&reads, Some(&found), true).unwrap();
    let refused = said(run.names_result(&at.join("reads.tsv"), &reads));
    assert!(
        refused.ends_with("reads.tsv.gz (output): this is also an input file and would be overwritten; choose another name"),
        "{refused}"
    );
    // A file that is opened after it was named as a result.
    let mut run = a_run(&[]);
    run.names_result(&at.join("out.tsv"), &at.join("out.tsv.gz"))
        .unwrap();
    write(at, "out.tsv.gz", "of an earlier run\n");
    let refused = said(run.opened(&at.join("out.tsv.gz"), Some(&found)));
    assert!(refused.contains("out.tsv.gz (output): this is also an input file"));
    // Two results in one file.
    let refused = said(run.names_result(&at.join("other.tsv.gz"), &at.join("./out.tsv.gz")));
    assert!(
        refused.contains(
            "out.tsv.gz (output): another result of the command is written under this name as well"
        ),
        "{refused}"
    );
    // The same name for a file that is written otherwise.
    let refused = said(run.names_result(&at.join("out.tsv"), &at.join("out.tsv")));
    assert!(
        refused.contains("another result of the command"),
        "{refused}"
    );
    // Saying the same twice is saying it once.
    run.names_result(&at.join("./out.tsv"), &at.join("out.tsv.gz"))
        .unwrap();
    assert_eq!(run.results.len(), 1);
    run.creates(&at.join("out.tsv.gz")).unwrap();
    let refused = said(run.creates(&at.join("out.tsv.gz")));
    assert!(refused.contains("writes two of its results to this file"));
    // The record of the run is none of its other files.
    let refused = said(run.will_write(&at.join("out.tsv.run.tsv")));
    assert!(refused.contains("the record of this run is written to this file"));
    let record = write(at, "out.tsv.run.tsv", "");
    let refused = said(run.reads(&record, std::fs::metadata(&record).ok().as_ref(), true));
    assert!(refused.contains("the record of the run would be written over it"));
    // The run ends, and gives up the lock of its result.
    drop(run);
    let mut run = a_run(&[]);
    run.reads(&record, std::fs::metadata(&record).ok().as_ref(), true)
        .unwrap();
    let refused = said(run.names_result(&at.join("out.tsv"), &at.join("out.tsv.gz")));
    assert!(
        refused.contains("out.tsv.run.tsv: the command reads this file, and the record"),
        "{refused}"
    );

    // The log is none of them.
    let log = at.join("run.log");
    let with_log = || Run::new("1.0", &[], Some(&log), false);
    let refused = said(with_log().reads(&at.join("./run.log"), Some(&found), true));
    assert!(
        refused.contains("run.log (log): this file is also given to the command"),
        "{refused}"
    );
    let refused = said(with_log().will_write(&log));
    assert!(refused.contains(
        "run.log: the command writes a file of this name, and the log of this run is written there as well (--log)"
    ));
    // Neither under the name the command was given for a result,
    // nor under the name of the file that is written.
    let refused = said(with_log().names_result(&at.join("run.log"), &at.join("run.log.gz")));
    assert!(
        refused.contains("run.log (log): this file is also given to the command"),
        "{refused}"
    );
    let refused = said(with_log().names_result(&at.join("run"), &log));
    assert!(refused.contains("run.log: the command writes a file of this name"));
    // Until a result is complete it is kept under its name followed
    // by `.part`: that name is a file the run writes, and so neither
    // a file it reads, nor its log, nor another of its results.
    let unfinished = write(at, "new.tsv.part", "an input of this name\n");
    let found = std::fs::metadata(&unfinished).unwrap();
    let mut run = a_run(&[]);
    run.reads(&unfinished, Some(&found), true).unwrap();
    let refused = said(run.names_result(&at.join("new.tsv"), &at.join("new.tsv")));
    assert!(
        refused.contains("new.tsv (output): until this file is complete, the command keeps it under its name followed by `.part`, and")
            && refused.contains("new.tsv.part is an input file that would be overwritten"),
        "{refused}"
    );
    let refused = said(run.creates_beside(&at.join("new.tsv")));
    assert!(refused.contains("this is also an input file"), "{refused}");
    let mut run = a_run(&[]);
    run.will_write(&at.join("new.tsv")).unwrap();
    let refused = said(run.opened(&unfinished, Some(&found)));
    assert!(
        refused.contains("new.tsv.part: the command reads this file, and it would be written over"),
        "{refused}"
    );
    let refused = said(run.will_write(&unfinished));
    assert!(
        refused.contains("differs from this one only by `.part` at the end"),
        "{refused}"
    );
    let mut run = a_run(&[]);
    run.will_write(&unfinished).unwrap();
    let refused = said(run.will_write(&at.join("new.tsv")));
    assert!(
        refused.contains("differs from this one only by `.part` at the end"),
        "{refused}"
    );
    let refused =
        said(Run::new("1.0", &[], Some(&unfinished), false).will_write(&at.join("new.tsv")));
    assert!(
        refused.contains("new.tsv.part (log): until the file")
            && refused.contains("new.tsv is complete, the command keeps it under this name"),
        "{refused}"
    );
    // Saying twice that a file is written is saying it once.
    let mut run = a_run(&[]);
    run.will_write(&at.join("new.tsv")).unwrap();
    run.will_write(&at.join("./new.tsv")).unwrap();
    assert_eq!(run.written.len(), 1);

    // Nor is the log the record of the run.
    let log = at.join("out.tsv.run.tsv");
    let refused = said(
        Run::new("1.0", &[], Some(&log), false)
            .names_result(&at.join("out.tsv"), &at.join("out.tsv.gz")),
    );
    assert!(
        refused.contains(
            "out.tsv.run.tsv: the record of this run is written to this file, and the log"
        ),
        "{refused}"
    );
}

/// A command may look at what an earlier run left under the name of
/// its result before it names the result (`table collect` asks
/// whether it wrote that table): the file is then what the run
/// replaces, and no input.
#[test]
fn the_earlier_result_may_be_looked_at_before_it_is_named() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let earlier = write(at, "all.tsv.gz", "of an earlier run\n");
    let found = std::fs::metadata(&earlier).unwrap();
    let mut run = a_run(&[]);
    run.opened(&earlier, Some(&found)).unwrap();
    run.names_result(&at.join("all.tsv"), &earlier).unwrap();
    assert!(run.inputs.is_empty());
    // Every run here ends before the next begins: a run holds the
    // lock of its result while it lasts.
    drop(run);
    // The same for what lies under the name the command was given
    // for a result that is written to a file of another name.
    let notes = write(at, "all.tsv", "notes of the user\n");
    let mut run = a_run(&[]);
    run.opened(&notes, std::fs::metadata(&notes).ok().as_ref())
        .unwrap();
    run.names_result(&notes, &earlier).unwrap();
    assert!(run.inputs.is_empty());
    drop(run);
    let mut run = a_run(&[]);
    run.reads(&notes, std::fs::metadata(&notes).ok().as_ref(), true)
        .unwrap();
    let refused = run.names_result(&notes, &earlier).unwrap_err().to_string();
    assert!(
        refused.contains("all.tsv (output): this is also an input file"),
        "{refused}"
    );
    // A file the command named as an input is never written over.
    let mut run = a_run(&[]);
    run.opened(&earlier, Some(&found)).unwrap();
    run.reads(&earlier, Some(&found), true).unwrap();
    assert!(run.names_result(&at.join("all.tsv"), &earlier).is_err());
}

/// The four steps of a run that ends well.
#[test]
fn a_run_that_ends_well_puts_its_results_in_place_and_writes_its_record() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let input = write(at, "in.tsv", "a\n1\n");
    let out = at.join("out.tsv");
    let mut run = a_run(&["table", "x", "in.tsv", "out.tsv"]);
    run.reads(&input, std::fs::metadata(&input).ok().as_ref(), true)
        .unwrap();
    run.names_result(&out, &out).unwrap();
    writes(&mut run, at, "out.tsv", "result\n");
    writes(&mut run, at, "out.tsv.side", "beside\n");
    // Until the run has ended nothing stands under the names, and the
    // run holds the lock of its result.
    assert_eq!(
        files(at),
        [
            "in.tsv",
            "out.tsv.lock",
            "out.tsv.part",
            "out.tsv.side.part"
        ]
    );
    run.put_in_place().unwrap();
    assert_eq!(
        files(at),
        ["in.tsv", "out.tsv", "out.tsv.run.tsv", "out.tsv.side"]
    );
    assert_eq!(text(&out), "result\n");
    let recorded = read_record(&record_of(&out)).unwrap();
    assert_eq!(recorded.layout, LAYOUT);
    assert_eq!(recorded.program, program_line("1.0"));
    assert_eq!(recorded.command, "table x in.tsv out.tsv");
    // The checksums and sizes are those `md5sum` and `wc -c` give
    // for the three files.
    let checked = |md5: &str, bytes: u64| (md5.to_string(), bytes);
    assert_eq!(
        recorded.read,
        BTreeMap::from([(
            text_of(&input),
            Some(checked("34ff2335cbe2045ddc3b78993d1e971d", 4))
        )])
    );
    assert_eq!(
        recorded.wrote,
        BTreeMap::from([
            (
                text_of(&out),
                checked("a5b1e83cd0273aefdf9cca2994b97c77", 7)
            ),
            (
                text_of(&at.join("out.tsv.side")),
                checked("2904f5d0ea3aefdeaeed796f0c85c7ec", 7)
            ),
        ])
    );
}

/// A run that stops removes what it wrote, and nothing else: not the
/// earlier result, not its record, not a file that lies beside them.
#[test]
fn a_run_that_stops_removes_only_what_it_wrote() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    // An earlier run of the same result.
    let mut first = a_run(&["first"]);
    first.names_result(&out, &out).unwrap();
    writes(&mut first, at, "out.tsv", "first result\n");
    writes(&mut first, at, "out.tsv.side", "first side\n");
    first.put_in_place().unwrap();
    write(at, "out.tsv.notes", "of the user\n");
    write(at, "out.fastq.gz", "raw reads\n");
    let before: Vec<(String, String)> = files(at)
        .into_iter()
        .map(|name| (name.clone(), text(&at.join(name))))
        .collect();

    let mut second = a_run(&["second"]);
    second.names_result(&out, &out).unwrap();
    assert!(second.earlier.is_some());
    writes(&mut second, at, "out.tsv", "second result\n");
    // The earlier result still stands while the new one is written.
    assert_eq!(text(&out), "first result\n");
    second.give_up();
    let after: Vec<(String, String)> = files(at)
        .into_iter()
        .map(|name| (name.clone(), text(&at.join(name))))
        .collect();
    assert_eq!(after, before);
}

/// A result that cannot take its name when the run is put in place
/// (a folder of that name appeared while the run worked) fails the
/// run. The files that still wait are removed, and nothing else: not
/// the folder, not a file beside it. The run leaves no record.
#[test]
fn a_result_that_cannot_take_its_name_fails_the_run_and_leaves_no_part() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    write(at, "out.tsv.notes", "of the user\n");
    let mut run = a_run(&["command"]);
    run.names_result(&out, &out).unwrap();
    writes(&mut run, at, "out.tsv", "result\n");
    writes(&mut run, at, "out.tsv.side", "beside\n");
    writes(&mut run, at, "out.tsv.last", "last\n");
    std::fs::create_dir(at.join("out.tsv.side")).unwrap();
    write(at, "out.tsv.side/inside", "of the user as well\n");
    let refused = run.put_in_place().unwrap_err().to_string();
    assert!(refused.contains("out.tsv.side"), "{refused}");
    assert_eq!(
        files(at),
        [
            "out.tsv",
            "out.tsv.notes",
            "out.tsv.run.tsv",
            "out.tsv.side"
        ],
        "the result put in place before, a record that says so, and the files of the user"
    );
    let left = read_record(&record_of(&out)).unwrap();
    assert!(left.placing);
    // The command is not taken for done, and what the run left is
    // replaced by a run that ends well.
    let mut again = a_run(&["command"]);
    again.names_result(&out, &out).unwrap();
    writes(&mut again, at, "out.tsv.other", "of the second run\n");
    again.put_in_place().unwrap();
    assert_eq!(
        files(at),
        [
            "out.tsv.notes",
            "out.tsv.other",
            "out.tsv.run.tsv",
            "out.tsv.side"
        ]
    );
    assert_eq!(text(&at.join("out.tsv.notes")), "of the user\n");
    assert_eq!(files(&at.join("out.tsv.side")), ["inside"]);
    assert_eq!(
        text(&at.join("out.tsv.side/inside")),
        "of the user as well\n"
    );
}

/// A run that is killed between the first and the last file it puts in
/// place leaves a record that lists the files of the run before it as
/// well. The next run removes those it does not write. (The earlier
/// record was gone by then, and a file of an earlier run stayed beside
/// the new result for good: the reads of a donor that the new sheet
/// does not have.)
#[test]
fn a_run_killed_while_it_puts_its_files_in_place_is_made_good_by_the_next() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    let mut first = a_run(&["first"]);
    first.names_result(&out, &out).unwrap();
    for name in ["out.tsv", "out.tsv.a", "out.tsv.b"] {
        writes(&mut first, at, name, "of the first run\n");
    }
    first.put_in_place().unwrap();
    // The second run writes two of the three, and comes as far as the
    // first of them.
    let mut second = a_run(&["second"]);
    second.names_result(&out, &out).unwrap();
    writes(&mut second, at, "out.tsv", "of the second run\n");
    writes(&mut second, at, "out.tsv.a", "of the second run\n");
    let recorded = Recorded {
        layout: LAYOUT.to_string(),
        program: second.program.clone(),
        folder: second.folder.clone(),
        command: second.command.clone(),
        wrote: second
            .finished
            .iter()
            .map(|file| (text_of(&file.name), md5_of(&file.part).unwrap()))
            .collect(),
        ..Recorded::default()
    };
    second.announce_placing(&record_of(&out), &recorded);
    std::fs::rename(at.join("out.tsv.part"), &out).unwrap();
    drop(second);
    let left = read_record(&record_of(&out)).unwrap();
    assert!(left.placing);
    assert_eq!(left.wrote.len(), 3);

    let mut third = a_run(&["second"]);
    third.names_result(&out, &out).unwrap();
    writes(&mut third, at, "out.tsv", "of the second run\n");
    writes(&mut third, at, "out.tsv.a", "of the second run\n");
    third.put_in_place().unwrap();
    assert_eq!(files(at), ["out.tsv", "out.tsv.a", "out.tsv.run.tsv"]);
    assert!(!read_record(&record_of(&out)).unwrap().placing);
    // Now it is done, and is not computed again.
    let mut fourth = a_run(&["second"]);
    assert!(matches!(
        fourth.names_result(&out, &out),
        Err(Error::AlreadyDone(_))
    ));
}

/// What the earlier run of a result wrote and the new run does not
/// write again is removed, when it is still what that run wrote. A
/// file the user changed stays, and so does every file the earlier
/// run did not write.
#[test]
fn what_an_earlier_run_wrote_is_removed_when_it_is_superseded() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    let mut first = a_run(&["first"]);
    first.names_result(&out, &out).unwrap();
    writes(&mut first, at, "out.tsv", "first result\n");
    writes(&mut first, at, "out.tsv.side", "first side\n");
    writes(&mut first, at, "out.tsv.other", "first other\n");
    writes(
        &mut first,
        at,
        "out.tsv.read-again",
        "first, read by the second\n",
    );
    first.put_in_place().unwrap();
    // The user changes one of the files and keeps notes of a
    // similar name.
    write(at, "out.tsv.other", "changed by the user\n");
    write(at, "out.tsv.side.notes", "of the user\n");
    write(at, "out.tsv.side2", "first side\n");

    let mut second = a_run(&["second"]);
    let read_again = at.join("out.tsv.read-again");
    second
        .reads(
            &read_again,
            std::fs::metadata(&read_again).ok().as_ref(),
            true,
        )
        .unwrap();
    second.names_result(&out, &out).unwrap();
    writes(&mut second, at, "out.tsv", "second result\n");
    second.put_in_place().unwrap();
    assert_eq!(
        files(at),
        [
            "out.tsv",
            "out.tsv.other",
            "out.tsv.read-again",
            "out.tsv.run.tsv",
            "out.tsv.side.notes",
            "out.tsv.side2",
        ],
        "out.tsv.side is gone, and nothing else"
    );
    assert_eq!(text(&out), "second result\n");
    assert_eq!(text(&at.join("out.tsv.other")), "changed by the user\n");
    let recorded = read_record(&record_of(&out)).unwrap();
    assert_eq!(recorded.command, "second");
    assert_eq!(recorded.wrote.keys().collect::<Vec<_>>(), [&text_of(&out)]);
}

/// A record that this build did not write is the record of another
/// run: it is replaced, and no file is removed because it lists it.
/// A record of version 0.12.0 lists files by guess, raw reads among
/// them.
#[test]
fn a_record_of_another_build_removes_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("plate");
    let reads = write(at, "plate.fastq.gz", "raw reads\n");
    let side = write(at, "plate.log", "wells\n");
    let entry = |path: &Path| {
        let (md5, bytes) = md5_of(path).unwrap();
        format!("wrote\t{}\t{md5}\t{bytes}\n", path.display())
    };
    let lists_both = format!("{}{}", entry(&reads), entry(&side));
    let this = program_line("1.0");
    let here = folder_seen_from(&record_of(&out));
    let records = [
        // As version 0.12.0 wrote it.
        format!("what\tvalue\tmd5\tbytes\nprogram\timmunediscover 1.0\t\t\ncommand\tfirst\t\t\n{lists_both}"),
        // Another build of this version.
        format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\timmunediscover 1.0, build 0000000000000000\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
        // This build, and another layout.
        format!("what\tvalue\tmd5\tbytes\nlayout\t1\t\t\nprogram\t{this}\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
        // This build, for a run in another folder: the names are
        // not the files of this run.
        format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\nfolder\t{here}/elsewhere\t\t\ncommand\tfirst\t\t\n{lists_both}"),
        format!("what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\ncommand\tfirst\t\t\n{lists_both}"),
    ];
    for record in records {
        std::fs::write(record_of(&out), &record).unwrap();
        let mut run = a_run(&["second"]);
        run.names_result(&out, &out).unwrap();
        assert!(run.earlier.is_none(), "{record}");
        writes(&mut run, at, "plate", "result\n");
        run.put_in_place().unwrap();
        assert_eq!(text(&reads), "raw reads\n", "{record}");
        assert_eq!(text(&side), "wells\n", "{record}");
        let recorded = read_record(&record_of(&out)).unwrap();
        assert_eq!(recorded.command, "second");
        assert_eq!(recorded.program, program_line("1.0"));
    }
    // The same list in a record of this build for a run in this
    // folder is trusted: the files are what the earlier run wrote.
    std::fs::write(
        record_of(&out),
        format!(
            "what\tvalue\tmd5\tbytes\nlayout\t2\t\t\nprogram\t{this}\t\t\nfolder\t{here}\t\t\ncommand\tfirst\t\t\n{lists_both}"
        ),
    )
    .unwrap();
    let mut run = a_run(&["second"]);
    run.names_result(&out, &out).unwrap();
    assert!(run.earlier.is_some());
    writes(&mut run, at, "plate", "result\n");
    run.put_in_place().unwrap();
    assert!(!reads.exists() && !side.exists());
}

/// The question whether a result is already there, and every way in
/// which the answer is no.
#[test]
fn a_result_is_already_there_only_when_nothing_has_changed() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let input = write(at, "in.tsv", "a\n1\n");
    let out = at.join("out.tsv");
    let found = |path: &Path| std::fs::metadata(path).ok();
    // A run of `command` that names `inputs` as what it reads.
    let reading = |command: &str, inputs: &[&Path]| -> Run {
        let mut run = a_run(&[command]);
        for input in inputs {
            run.reads(input, found(input).as_ref(), true).unwrap();
        }
        run
    };
    let again = |command: &str, inputs: &[&Path]| -> Result<()> {
        reading(command, inputs).names_result(&out, &out)
    };
    let mut first = reading("command", &[&input]);
    first.names_result(&out, &out).unwrap();
    writes(&mut first, at, "out.tsv", "result\n");
    first.put_in_place().unwrap();
    let record = text(&record_of(&out));

    let why = |recorded: &Recorded, command: &str, inputs: &[&Path]| {
        let mut run = reading(command, inputs);
        run.keeps_record_at(&record_of(&out)).unwrap();
        run.differs_from(recorded)
    };
    let recorded = read_record(&record_of(&out)).unwrap();
    // The same run.
    assert_eq!(why(&recorded, "command", &[&input]), None);
    match again("command", &[&input]) {
        Err(Error::AlreadyDone(said)) => assert!(
            said.contains(
                "out.tsv is already there: the same command was run on the same files before"
            ),
            "{said}"
        ),
        other => panic!("{other:?}"),
    }
    // Other settings, another input.
    assert_eq!(
        why(&recorded, "other", &[&input]).unwrap(),
        "the command or its settings are other ones"
    );
    let second = write(at, "second.tsv", "a\n2\n");
    assert_eq!(
        why(&recorded, "command", &[&input, &second]).unwrap(),
        "other files are read"
    );
    // Another build, another layout.
    let mut other = read_record(&record_of(&out)).unwrap();
    other.program = "immunediscover 1.0, build 0000000000000000".to_string();
    assert_eq!(
        why(&other, "command", &[&input]).unwrap(),
        format!(
            "it was written by immunediscover 1.0, build 0000000000000000, this is immunediscover 1.0, build {BUILD}"
        )
    );
    let mut other = read_record(&record_of(&out)).unwrap();
    other.layout = String::new();
    assert!(why(&other, "command", &[&input])
        .unwrap()
        .contains("not laid out"));
    // A run in another folder.
    let mut other = read_record(&record_of(&out)).unwrap();
    other.folder.push_str("/elsewhere");
    assert_eq!(
        why(&other, "command", &[&input]).unwrap(),
        "it was written by a run in another folder, so the files it names are not the files of this run"
    );
    // A record that lists no result stands for none.
    let mut other = read_record(&record_of(&out)).unwrap();
    other.wrote.clear();
    assert_eq!(
        why(&other, "command", &[&input]).unwrap(),
        "it lists no file that was written"
    );
    // Standard input cannot be compared.
    let mut other = read_record(&record_of(&out)).unwrap();
    other.read.insert(STANDARD_INPUT.to_string(), None);
    assert!(why(&other, "command", &[&input])
        .unwrap()
        .starts_with("it read standard input"));
    // A file that changed, with the same size and with another; a
    // file that is gone.
    std::fs::write(&input, "a\n2\n").unwrap();
    assert!(why(&recorded, "command", &[&input])
        .unwrap()
        .ends_with("in.tsv has changed"));
    std::fs::write(&input, "a\n1\n").unwrap();
    std::fs::write(&out, "result and more\n").unwrap();
    assert!(why(&recorded, "command", &[&input])
        .unwrap()
        .ends_with("out.tsv has changed"));
    std::fs::remove_file(&out).unwrap();
    assert!(why(&recorded, "command", &[&input])
        .unwrap()
        .ends_with("out.tsv is not there any more"));
    assert!(again("command", &[&input]).is_ok());
    assert_eq!(text(&record_of(&out)), record);
}

/// An input that is not the file any more that the run first met
/// cannot be vouched for, and the run leaves no record; its result
/// is put in place all the same.
#[test]
fn a_run_whose_input_changed_leaves_no_record() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    for change in ["longer", "gone", "same size, later"] {
        let input = write(at, "in.tsv", "a\n1\n");
        let _ = std::fs::remove_file(record_of(&out));
        let mut run = a_run(&["command"]);
        run.opened(&input, std::fs::metadata(&input).ok().as_ref())
            .unwrap();
        run.names_result(&out, &out).unwrap();
        match change {
            "longer" => std::fs::write(&input, "a\n1\n2\n").unwrap(),
            "gone" => std::fs::remove_file(&input).unwrap(),
            _ => {
                // The same bytes in number, written at another time.
                let met = run.inputs[0].stamp.unwrap();
                run.inputs[0].stamp = Some(Stamp {
                    changed: met
                        .changed
                        .map(|time| time - std::time::Duration::from_secs(5)),
                    ..met
                });
                std::fs::write(&input, "a\n2\n").unwrap();
            }
        }
        assert_eq!(
            run.read_by_the_run().unwrap_err(),
            [text_of(&input)],
            "{change}"
        );
        writes(&mut run, at, "out.tsv", "result\n");
        run.put_in_place().unwrap();
        assert_eq!(text(&out), "result\n", "{change}");
        assert!(!record_of(&out).exists(), "{change}");
    }
}

/// A run that ends well without a result leaves no record. What the
/// earlier run of that result wrote is removed with its record: it
/// is not what the command gives now.
#[test]
fn a_run_without_a_result_leaves_no_record() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    let mut run = a_run(&["first"]);
    run.names_result(&out, &out).unwrap();
    run.put_in_place().unwrap();
    assert!(files(at).is_empty());

    let mut first = a_run(&["first"]);
    first.names_result(&out, &out).unwrap();
    writes(&mut first, at, "out.tsv", "first result\n");
    first.put_in_place().unwrap();
    write(at, "out.tsv.notes", "of the user\n");
    let mut second = a_run(&["second"]);
    second.names_result(&out, &out).unwrap();
    second.put_in_place().unwrap();
    assert_eq!(files(at), ["out.tsv.notes"]);

    // A record this build did not write stays with its files.
    write(at, "out.tsv", "of 0.12.0\n");
    let old = "what\tvalue\tmd5\tbytes\nprogram\timmunediscover 0.12.0\t\t\ncommand\tfirst\t\t\n";
    write(at, "out.tsv.run.tsv", old);
    let mut third = a_run(&["third"]);
    third.names_result(&out, &out).unwrap();
    third.put_in_place().unwrap();
    assert_eq!(files(at), ["out.tsv", "out.tsv.notes", "out.tsv.run.tsv"]);
    assert_eq!(text(&record_of(&out)), old);
}

/// A run that read standard input says so in its record, without a
/// checksum.
#[test]
fn standard_input_is_in_the_record_without_a_checksum() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let out = at.join("out.tsv");
    let mut run = a_run(&["command", "-"]);
    run.names_result(&out, &out).unwrap();
    run.standard_input = true;
    writes(&mut run, at, "out.tsv", "result\n");
    run.put_in_place().unwrap();
    let recorded = read_record(&record_of(&out)).unwrap();
    assert_eq!(
        recorded.read,
        BTreeMap::from([(STANDARD_INPUT.to_string(), None)])
    );
    let mut again = a_run(&["command", "-"]);
    again.names_result(&out, &out).unwrap();
    assert!(again.earlier.is_some(), "computed anew, and trusted");
}

#[test]
fn a_run_that_stops_removes_the_empty_folders_it_made_and_no_other() {
    let dir = tempfile::tempdir().unwrap();
    let at = dir.path();
    let kept = at.join("kept");
    std::fs::create_dir(&kept).unwrap();
    let mut run = a_run(&["preprocess", "demultiplex"]);
    let deeper = at.join("made").join("deeper");
    let missing: Vec<PathBuf> = deeper
        .ancestors()
        .take_while(|folder| !folder.exists())
        .map(Path::to_path_buf)
        .collect();
    assert_eq!(missing, [deeper.clone(), at.join("made")]);
    std::fs::create_dir_all(&deeper).unwrap();
    run.folders.extend(missing);
    let full = at.join("full");
    std::fs::create_dir(&full).unwrap();
    write(&full, "note.txt", "kept");
    run.folders.push(full.clone());
    run.folders.push(kept.join("inner"));
    run.give_up();
    assert!(!at.join("made").exists());
    assert!(full.join("note.txt").exists());
    assert!(kept.exists());
}
