use cargogene_import::{AbifValue, Entry, Format, Limits, Token, import, import_cram};
use flate2::{Compression, write::GzEncoder};
use noodles::{
    bam, bcf, cram, fasta, sam, vcf,
    vcf::variant::record::{Info, Samples},
};
use std::{
    fs::{self, File},
    io::{self, Read, Write},
    path::PathBuf,
    sync::atomic::AtomicBool,
};
use tempfile::TempDir;

fn write(dir: &TempDir, name: &str, bytes: &[u8]) -> PathBuf {
    let path = dir.path().join(name);
    fs::write(&path, bytes).unwrap();
    path
}

fn inspect(name: &str, bytes: &[u8], format: Format) -> Vec<Entry> {
    let dir = TempDir::new().unwrap();
    inspect_path(write(&dir, name, bytes), format)
}

fn inspect_path(path: PathBuf, format: Format) -> Vec<Entry> {
    let cancel = AtomicBool::new(false);
    let doc = import(&path, Limits::default(), &cancel)
        .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    assert_eq!(doc.format, format);
    let mut entries = Vec::new();
    doc.visit(&cancel, |entry| {
        entries.push(entry);
        Ok(())
    })
    .unwrap();
    entries
}

#[test]
fn original_snapshot_and_indexed_fasta_are_stable() {
    let dir = TempDir::new().unwrap();
    let input = b">seq label\r\nACGT\r\nnR*-\r\n?";
    let path = write(&dir, "sample.fa", input);
    let index = write(&dir, "sample.fa.fai", b"seq\t9\t12\t4\t6\n");
    let cancel = AtomicBool::new(false);
    let document = import(&path, Limits::default(), &cancel).unwrap();
    assert_eq!(document.records[0].length, 9);
    assert!(document.index_revision.is_some());
    fs::write(&path, b">changed\nGGGG").unwrap();
    let mut original = Vec::new();
    document
        .open_original()
        .unwrap()
        .read_to_end(&mut original)
        .unwrap();
    assert_eq!(original, input);
    assert_eq!(
        document
            .read_indexed_sequence(b"seq", 2..9, &cancel)
            .unwrap(),
        b"GTnR*-?"
    );
    assert_eq!(
        document
            .read_indexed_sequence(b"seq", 9..9, &cancel)
            .unwrap(),
        b""
    );
    assert!(
        document
            .read_indexed_sequence(b"seq", 0..10, &cancel)
            .is_err()
    );
    let mut symbols = Vec::new();
    document
        .visit(&cancel, |entry| {
            if let Entry::FastaSymbols(chunk) = entry {
                symbols.extend(chunk);
            }
            Ok(())
        })
        .unwrap();
    assert_eq!(symbols, b"ACGTnR*-?");
    fs::write(&path, input).unwrap();
    fs::write(index, b"seq\t9\t11\t4\t6\n").unwrap();
    assert!(import(&path, Limits::default(), &cancel).is_err());
}

#[test]
fn wrapped_gzip_fastq_preserves_all_fields_and_uses_uncompressed_offsets() {
    let dir = TempDir::new().unwrap();
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder
        .write_all(b"@SQ\tlabel\nACnR\n*-\n+annot\n@+IJ\n!~\n")
        .unwrap();
    let compressed = encoder.finish().unwrap();
    let path = write(&dir, "reads.fastq.gz", &compressed);
    write(&dir, "reads.fastq.gz.fai", b"SQ\t6\t10\t4\t5\t25\n");
    let cancel = AtomicBool::new(false);
    let doc = import(&path, Limits::default(), &cancel).unwrap();
    assert_eq!(doc.format, Format::Fastq);
    assert_eq!(doc.bytes, compressed.len() as u64);
    assert_eq!(
        doc.read_indexed_sequence(b"SQ", 3..6, &cancel).unwrap(),
        b"R*-"
    );
    assert_eq!(
        doc.read_indexed_quality(b"SQ", 2..6, &cancel).unwrap(),
        b"IJ!~"
    );
    doc.visit(&cancel, |entry| {
        let Entry::Fastq(read) = entry else {
            panic!("Expected a FASTQ read.")
        };
        assert_eq!(read.header, b"SQ\tlabel");
        assert_eq!(read.sequence, b"ACnR*-");
        assert_eq!(read.separator, b"annot");
        assert_eq!(read.quality, b"@+IJ!~");
        Ok(())
    })
    .unwrap();
}

#[test]
fn rejects_truncated_reads_and_honors_cancel_before_open() {
    let dir = TempDir::new().unwrap();
    let path = write(&dir, "reads.fq", b"@r\nACGT\n+\n!\n");
    assert_eq!(
        import(&path, Limits::default(), &AtomicBool::new(false))
            .err()
            .unwrap()
            .kind(),
        io::ErrorKind::InvalidData
    );
    assert_eq!(
        import(&path, Limits::default(), &AtomicBool::new(true))
            .err()
            .unwrap()
            .kind(),
        io::ErrorKind::Interrupted
    );
}

#[test]
fn annotated_sequences_retain_metadata_and_compound_locations() {
    let genbank = b"LOCUS       sample                     8 bp    DNA     circular PLN 01-JAN-2000\nDEFINITION  Sample.\nACCESSION   C00001\nVERSION     C00001.1\nFEATURES             Location/Qualifiers\n     misc_feature    complement(join(7..8,1..3))\n                     /pseudo\n                     /note=\"first\n                     /second\"\nORIGIN\n        1 acgtnrya\n//\n";
    let embl = b"ID   C00001; SV 1; circular; genomic DNA; STD; PLN; 8 BP.\nXX\nAC   C00001;\nFH   Key             Location/Qualifiers\nFT   misc_feature    complement(join(7..8,1..3))\nFT                   /pseudo\nFT                   /note=\"first\nFT                   /second\"\nSQ   Sequence 8 BP;\n     acgtnrya                                                               8\n//\n";
    for (name, bytes, format) in [
        ("sample.gb", &genbank[..], Format::GenBank),
        ("sample.embl", &embl[..], Format::Embl),
    ] {
        let entries = inspect(name, bytes, format);
        let record = entries
            .iter()
            .find_map(|entry| match entry {
                Entry::AnnotatedSequence(record) => Some(record),
                _ => None,
            })
            .expect("Expected an annotated record.");
        assert!(entries.iter().any(
            |entry| matches!(entry, Entry::AnnotatedSymbols(symbols) if symbols == b"acgtnrya")
        ));
        assert!(record.sections[0].lines[0].contains("circular"));
        assert_eq!(record.sequence_length, 8);
        assert_eq!(
            record.header.topology,
            Some(cargogene_import::Topology::Circular)
        );
        let feature = &record.features[0];
        assert_eq!(feature.kind, "misc_feature");
        assert_eq!(feature.location, "complement(join(7..8,1..3))");
        let Some(gb_io::seq::Location::Complement(location)) = &feature.parsed_location else {
            panic!("Expected the reverse strand.")
        };
        let gb_io::seq::Location::Join(parts) = location.as_ref() else {
            panic!("Expected a compound location.")
        };
        assert_eq!(parts[0].find_bounds().unwrap(), (6, 8));
        assert_eq!(parts[1].find_bounds().unwrap(), (0, 3));
        assert_eq!(feature.qualifiers[0].value, None);
        assert_eq!(
            feature.qualifiers[1].value.as_deref(),
            Some("\"first\n/second\"")
        );
    }
}

#[test]
fn csv_and_tsv_keep_quoted_and_empty_fields() {
    for (name, bytes, format, middle) in [
        (
            "data.csv",
            &b"x,\"y,\nz\",\n"[..],
            Format::Csv,
            &b"y,\nz"[..],
        ),
        (
            "data.tsv",
            &b"x\t\"y\tz\"\t\n"[..],
            Format::Tsv,
            &b"y\tz"[..],
        ),
        ("literal.csv", &b">name,x,\n"[..], Format::Csv, &b"x"[..]),
    ] {
        let entries = inspect(name, bytes, format);
        let Entry::TableRow(row) = &entries[0] else {
            panic!("Expected a row.")
        };
        assert_eq!(row.len(), 3);
        assert_eq!(row.get(1), Some(middle));
        assert_eq!(row.get(2), Some(&b""[..]));
    }
}

#[test]
fn xlsx_preserves_cell_types_formulas_and_merges() {
    let workbook = include_bytes!("fixtures/cells.xlsx");
    let entries = inspect("cells.xlsx", workbook, Format::Workbook);
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::Sheet(sheet) if sheet.name == "Sample"))
    );
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::WorkbookCell {
        position: (0, 0), value: calamine::Data::String(value), formula: None,
    } if value == "sample"))
    );
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::WorkbookCell {
        position: (3, 2), value: calamine::Data::Float(6.0),
        formula: Some(calamine::XlsxFormulaMetadata::Normal { formula }),
    } if formula == "2*3"))
    );
    assert!(entries.iter().any(|entry| matches!(entry, Entry::SheetMerges(ranges) if ranges[0].start == (0,0) && ranges[0].end == (0,1))));
}

#[test]
fn alignments_keep_sequences_cigar_and_auxiliary_fields() {
    let raw = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:sq0\tLN:20\n@CO\ttest comment\nread\t16\tsq0\t2\t60\t2M1I1M\t*\t0\t0\tACGT\tIIII\tNM:i:1\tXA:B:i,1,-2\n";
    let dir = TempDir::new().unwrap();
    let mut sam = sam::io::Reader::new(&raw[..]);
    let header = sam.read_header().unwrap();
    let record = sam.records().next().unwrap().unwrap();
    let bam_path = dir.path().join("in.bam");
    let mut writer = bam::io::Writer::new(File::create(&bam_path).unwrap());
    writer.write_header(&header).unwrap();
    sam::alignment::io::Write::write_alignment_record(&mut writer, &header, &record).unwrap();
    writer.try_finish().unwrap();
    for (path, format) in [
        (write(&dir, "in.sam", raw), Format::Sam),
        (bam_path, Format::Bam),
    ] {
        let entries = inspect_path(path, format);
        assert!(
            matches!(&entries[0], Entry::AlignmentHeader(header) if header.comments().len() == 1)
        );
        let Entry::Alignment(record) = &entries[1] else {
            panic!("Expected an alignment.")
        };
        assert!(record.flags().is_reverse_complemented());
        assert_eq!(usize::from(record.alignment_start().unwrap()), 2);
        assert_eq!(record.sequence().as_ref(), b"ACGT");
        assert_eq!(record.quality_scores().as_ref(), &[40; 4]);
        assert_eq!(record.data().len(), 2);
    }
}

#[test]
fn bam_checks_declared_sizes_in_raw_and_bgzf_streams() {
    let dir = TempDir::new().unwrap();
    let cancel = AtomicBool::new(false);
    let raw = b"@HD\tVN:1.6\n@SQ\tSN:sq0\tLN:20\nread\t0\tsq0\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    let mut reader = sam::io::Reader::new(&raw[..]);
    let header = reader.read_header().unwrap();
    let record = reader.records().next().unwrap().unwrap();
    let mut writer = bam::io::Writer::from(Vec::new());
    writer.write_header(&header).unwrap();
    sam::alignment::io::Write::write_alignment_record(&mut writer, &header, &record).unwrap();
    let valid = writer.into_inner();
    let text_size = u32::from_le_bytes(valid[4..8].try_into().unwrap()) as usize;
    let name_offset = 8 + text_size + 4;
    let name_size =
        u32::from_le_bytes(valid[name_offset..name_offset + 4].try_into().unwrap()) as usize;
    let record_offset = name_offset + 4 + name_size + 4;
    let record_size =
        u32::from_le_bytes(valid[record_offset..record_offset + 4].try_into().unwrap()) as usize;
    let limits = Limits {
        header_bytes: b"@SQ\tSN:sq0\tLN:20".len(),
        total_header_bytes: text_size + 8 + name_size,
        item_bytes: record_size,
        ..Limits::default()
    };

    for (offset, expected) in [
        (4, "header size limit"),
        (name_offset, "header size limit"),
        (record_offset, "item size limit"),
    ] {
        let mut oversized = valid[..offset].to_vec();
        oversized.extend_from_slice(&4096u32.to_le_bytes());
        let mut bgzf = bam::io::Writer::new(Vec::new()).into_inner();
        bgzf.write_all(&oversized).unwrap();
        for (name, data) in [
            ("oversized.bam", oversized),
            ("oversized.bam.bgz", bgzf.finish().unwrap()),
        ] {
            let path = write(&dir, name, &data);
            let error = import(&path, limits, &cancel).err().unwrap();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert!(error.to_string().contains(expected), "{name}: {error}");
        }
    }

    let mut bgzf = bam::io::Writer::new(Vec::new()).into_inner();
    bgzf.write_all(&valid).unwrap();
    for (name, data) in [
        ("exact.bam", valid),
        ("exact.bam.bgz", bgzf.finish().unwrap()),
    ] {
        let path = write(&dir, name, &data);
        assert!(import(&path, limits, &cancel).is_ok(), "{name}");
        let smaller = Limits {
            header_bytes: limits.header_bytes - 1,
            ..limits
        };
        let error = import(&path, smaller, &cancel).err().unwrap();
        assert!(
            error.to_string().contains("header size limit"),
            "{name}: {error}"
        );
    }
}

#[test]
fn sam_and_vcf_enforce_header_and_record_limits() {
    let dir = TempDir::new().unwrap();
    let cancel = AtomicBool::new(false);
    for (name, first, second, record) in [
        (
            "limits.sam",
            "@HD\tVN:1.6",
            "@CO\ttest comment",
            "read\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII",
        ),
        (
            "limits.vcf",
            "##fileformat=VCFv4.3",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "sq0\t1\t.\tA\tC\t.\tPASS\t.",
        ),
    ] {
        let contents = format!("{first}\r\n{second}\r\n{record}");
        let path = write(&dir, name, contents.as_bytes());
        let exact = Limits {
            header_bytes: first.len().max(second.len()),
            total_header_bytes: first.len() + second.len(),
            item_bytes: record.len(),
            ..Limits::default()
        };
        assert!(import(&path, exact, &cancel).is_ok(), "{name}");
        for (limits, message) in [
            (
                Limits {
                    header_bytes: exact.header_bytes - 1,
                    ..exact
                },
                "header size limit",
            ),
            (
                Limits {
                    total_header_bytes: exact.total_header_bytes - 1,
                    ..exact
                },
                "header size limit",
            ),
            (
                Limits {
                    item_bytes: exact.item_bytes - 1,
                    ..exact
                },
                "item size limit",
            ),
        ] {
            let error = import(&path, limits, &cancel).err().unwrap();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert!(error.to_string().contains(message), "{name}: {error}");
        }
    }
}

#[test]
fn indexed_fasta_enforces_definition_limits_during_index_verification() {
    let dir = TempDir::new().unwrap();
    let fasta = write(
        &dir,
        "limits.fa",
        b">a long definition\nAC\n>b another definition\nGT\n",
    );
    write(&dir, "limits.fa.fai", b"a\t2\t19\t2\t3\nb\t2\t44\t2\t3\n");
    let cancel = AtomicBool::new(false);
    let limits = Limits {
        header_bytes: 20,
        total_header_bytes: 38,
        ..Limits::default()
    };
    assert!(import(&fasta, limits, &cancel).is_ok());
    for limits in [
        Limits {
            header_bytes: 19,
            ..limits
        },
        Limits {
            total_header_bytes: 36,
            ..limits
        },
    ] {
        let error = import(&fasta, limits, &cancel).err().unwrap();
        assert!(
            error.to_string().contains("FASTA definition exceeds"),
            "{error}"
        );
        let cram = dir.path().join("reference.cram");
        let error = import_cram(&cram, &fasta, limits, &cancel).err().unwrap();
        assert!(
            error.to_string().contains("FASTA definition exceeds"),
            "{error}"
        );
    }
}

#[test]
fn cram_import_resolves_an_explicit_indexed_reference() {
    let dir = TempDir::new().unwrap();
    let reference = write(&dir, "ref.fa", b">sq0\nACGTACGTACGTACGTACGT\n");
    write(&dir, "ref.fa.fai", b"sq0\t20\t5\t20\t21\n");
    let repository = fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
        fasta::io::indexed_reader::Builder::default()
            .build_from_path(&reference)
            .unwrap(),
    ));
    let raw = b"@HD\tVN:1.6\n@SQ\tSN:sq0\tLN:20\nread\t0\tsq0\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    let mut sam = sam::io::Reader::new(&raw[..]);
    let header = sam.read_header().unwrap();
    let record = sam.records().next().unwrap().unwrap();
    let path = dir.path().join("in.cram");
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository)
        .build_from_writer(File::create(&path).unwrap());
    writer.write_header(&header).unwrap();
    sam::alignment::io::Write::write_alignment_record(&mut writer, &header, &record).unwrap();
    writer.try_finish(&header).unwrap();
    let cancel = AtomicBool::new(false);
    let doc = import_cram(&path, &reference, Limits::default(), &cancel).unwrap();
    assert!(doc.reference_revision.is_some());
    assert!(doc.reference_index_revision.is_some());
    let mut reads = 0;
    doc.visit(&cancel, |entry| {
        if let Entry::Alignment(record) = entry {
            assert_eq!(record.sequence().as_ref(), b"ACGT");
            reads += 1;
        }
        Ok(())
    })
    .unwrap();
    assert_eq!(reads, 1);
}

#[test]
fn vcf_and_bcf_preserve_info_filters_and_genotypes() {
    let raw = b"##fileformat=VCFv4.3\n##contig=<ID=sq0,length=100>\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\nsq0\t2\tid1\tA\tT,G\t17\tPASS\tDP=12\tGT\t1|2\t./.\n";
    let dir = TempDir::new().unwrap();
    let mut reader = vcf::io::Reader::new(&raw[..]);
    let header = reader.read_header().unwrap();
    let record = reader.records().next().unwrap().unwrap();
    let path = dir.path().join("in.bcf");
    let mut writer = bcf::io::Writer::new(File::create(&path).unwrap());
    writer.write_header(&header).unwrap();
    vcf::variant::io::Write::write_variant_record(&mut writer, &header, &record).unwrap();
    writer.try_finish().unwrap();
    let vcf = inspect("in.vcf", raw, Format::Vcf);
    let bcf = inspect_path(path, Format::Bcf);
    let (Entry::Variant(a), Entry::Variant(b)) = (&vcf[1], &bcf[1]) else {
        panic!("Expected variants.")
    };
    assert_eq!(a, b);
    assert_eq!(a.reference_bases(), "A");
    assert_eq!(a.info().len(), 1);
    assert_eq!(a.samples().len(), 2);
    assert_eq!(usize::from(a.variant_start().unwrap()), 2);
}

#[test]
fn feature_and_interval_formats_keep_attributes_and_coordinates() {
    let gff = inspect("x.gff3", b"##gff-version 3\nchr\tsrc\tgene\t2\t5\t.\t-\t.\tID=g;Note=a%20b;Parent=x,y\n##FASTA\n>chr\nAcgN\n", Format::Gff3);
    assert!(
        matches!(&gff[1], Entry::Feature(record) if record.range == (1..5) && record.attributes.len() == 3)
    );
    assert!(matches!(&gff[4], Entry::FastaSymbols(symbols) if symbols == b"AcgN"));
    let gtf = inspect(
        "x.gtf",
        b"# comment\nchr\tsrc\tCDS\t2\t5\t.\t-\t1\tgene_id \"g\"; transcript_id \"t\";\n",
        Format::Gtf,
    );
    assert!(matches!(&gtf[1], Entry::Feature(record) if record.attributes.len() == 2));
    let bed = inspect(
        "x.bed",
        b"track name=test\nchr\t10\t25\tname\t9\t-\t11\t20\t1,2,3\t2\t3,5,\t0,9,\textra\n",
        Format::Bed,
    );
    assert!(matches!(&bed[1], Entry::Bed(record)
        if record.range == (10..25) && record.strand == Some('-')
        && record.block_starts.as_deref() == Some(&[0,9][..]) && record.extra_columns == ["extra"]));
    let wig = inspect("x.wig", b"fixedStep chrom=chr start=2 step=3 span=2\n1.25\n0\nvariableStep chrom=chr span=1\n7 -0.5\n", Format::Wig);
    let intervals: Vec<_> = wig
        .iter()
        .filter_map(|entry| match entry {
            Entry::Coverage(value) => Some((value.range.clone(), value.value)),
            _ => None,
        })
        .collect();
    assert_eq!(intervals, [(1..3, 1.25), (4..6, 0.0), (6..7, -0.5)]);
    let bg = inspect("x.bedgraph", b"chr 2 5 -1.5\n", Format::BedGraph);
    assert!(
        matches!(&bg[0], Entry::Coverage(value) if value.range == (2..5) && value.value == -1.5)
    );
}

#[test]
fn nexus_and_newick_keep_comments_translations_and_other_blocks() {
    let newick = inspect(
        "tree.nwk",
        b"[&R]('A;B':1.0,([nested[comment]]B:2,C:3)90:4)root;",
        Format::Newick,
    );
    let Entry::Tree(tree) = &newick[0] else {
        panic!("Expected a tree.")
    };
    assert_eq!(tree.nodes[tree.root].comments, ["&R"]);
    assert_eq!(tree.nodes[1].label.as_deref(), Some("A;B"));
    assert_eq!(tree.nodes[3].comments, ["nested[comment]"]);
    assert_eq!(tree.nodes[2].label.as_deref(), Some("90"));
    let nexus = inspect("tree.nex", b"#NEXUS\nBEGIN DATA;\nMATRIX\nA ACT\nB AGT\n; END;\nBEGIN TREES;\nTRANSLATE 1 'A sample', 2 B; TREE * example = [&R] (1:1,2:2);\nEND;\n", Format::Nexus);
    assert!(nexus.iter().any(|entry| matches!(entry, Entry::TreeTranslation(table) if table.entries[0] == ("1".into(), "A sample".into()))));
    assert!(nexus.iter().any(|entry| matches!(entry, Entry::Tree(tree) if tree.name.as_deref() == Some("example") && tree.default)));
    assert!(
        nexus
            .iter()
            .any(|entry| matches!(entry, Entry::TreeStatement(statement)
        if statement.block.as_deref() == Some("DATA")
        && statement.tokens.contains(&Token::Word("MATRIX".into()))
        && statement.tokens.iter().filter(|t| **t == Token::LineBreak).count() >= 3))
    );
}

#[test]
fn newick_and_nexus_decode_only_unquoted_underscores() {
    let newick = inspect(
        "labels.nwk",
        b"((Homo_sapiens,'Homo_sapiens')Inner_node,'O''Brien_sample')Root_node;",
        Format::Newick,
    );
    let Entry::Tree(tree) = &newick[0] else {
        panic!("Expected a tree.")
    };
    let root = &tree.nodes[tree.root];
    let inner = &tree.nodes[root.children[0]];
    assert_eq!(root.label.as_deref(), Some("Root node"));
    assert_eq!(inner.label.as_deref(), Some("Inner node"));
    assert_eq!(
        tree.nodes[inner.children[0]].label.as_deref(),
        Some("Homo sapiens")
    );
    assert_eq!(
        tree.nodes[inner.children[1]].label.as_deref(),
        Some("Homo_sapiens")
    );
    assert_eq!(
        tree.nodes[root.children[1]].label.as_deref(),
        Some("O'Brien_sample")
    );

    let nexus = inspect(
        "labels.nex",
        b"#NEXUS\nBEGIN TREES;\nTRANSLATE tip_id Homo_sapiens, 'tip_id' 'Homo_sapiens';\nTREE tree_name = (tip_id,'tip_id');\nEND;\n",
        Format::Nexus,
    );
    let labels = nexus
        .iter()
        .find_map(|entry| match entry {
            Entry::TreeTranslation(table) => Some(&table.entries),
            _ => None,
        })
        .unwrap();
    assert_eq!(
        labels,
        &[
            ("tip id".into(), "Homo sapiens".into()),
            ("tip_id".into(), "Homo_sapiens".into()),
        ]
    );

    let tree = nexus
        .iter()
        .find_map(|entry| match entry {
            Entry::Tree(tree) => Some(tree),
            _ => None,
        })
        .unwrap();
    assert_eq!(tree.name.as_deref(), Some("tree name"));
    for (child, (key, _)) in tree.nodes[tree.root].children.iter().zip(labels) {
        assert_eq!(tree.nodes[*child].label.as_deref(), Some(key.as_str()));
    }
    assert!(
        nexus
            .iter()
            .any(|entry| matches!(entry, Entry::TreeStatement(statement)
        if statement.command.as_deref() == Some("TRANSLATE")
        && statement.tokens.contains(&Token::Word("Homo_sapiens".into()))
        && statement.tokens.contains(&Token::Quoted("Homo_sapiens".into()))))
    );
}

#[test]
fn chromatograms_preserve_directory_metadata_and_trace_values() {
    let mut abif = vec![0; 96];
    abif[..4].copy_from_slice(b"ABIF");
    abif[4..6].copy_from_slice(&101u16.to_be_bytes());
    abif[6..10].copy_from_slice(b"tdir");
    put(&mut abif, 18, 2);
    put(&mut abif, 22, 56);
    put(&mut abif, 26, 34);
    abif[34..38].copy_from_slice(b"PBAS");
    abif[42..44].copy_from_slice(&2u16.to_be_bytes());
    put(&mut abif, 46, 4);
    put(&mut abif, 50, 4);
    abif[54..58].copy_from_slice(b"AcgN");
    abif[62..66].copy_from_slice(b"DATA");
    abif[70..72].copy_from_slice(&4u16.to_be_bytes());
    put(&mut abif, 74, 3);
    put(&mut abif, 78, 6);
    put(&mut abif, 82, 90);
    abif[90..].copy_from_slice(&[0, 10, 0xff, 0xfe, 1, 0]);
    let entries = inspect("trace.ab1", &abif, Format::Abif);
    assert!(matches!(
        &entries[0],
        Entry::AbifHeader { version: 101, .. }
    ));
    assert!(
        matches!(&entries[1], Entry::AbifField { field, value: AbifValue::Characters(value) } if field.tag == *b"PBAS" && value == b"AcgN")
    );
    assert!(
        matches!(&entries[2], Entry::AbifField { value: AbifValue::Shorts(samples), .. } if samples == &[10, -2, 256])
    );

    for planar in [false, true] {
        let mut scf = vec![0; 128];
        scf[..4].copy_from_slice(b".scf");
        put(&mut scf, 4, 3);
        put(&mut scf, 8, 128);
        put(&mut scf, 12, 1);
        put(&mut scf, 24, 140);
        put(&mut scf, 28, 5);
        put(&mut scf, 32, 152);
        scf[36..40].copy_from_slice(if planar { b"3.00" } else { b"2.00" });
        put(&mut scf, 40, 1);
        put(&mut scf, 48, 2);
        put(&mut scf, 52, 157);
        scf.extend_from_slice(if planar {
            &[250, 16, 248, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        } else {
            &[250, 0, 0, 0, 4, 0, 0, 0, 6, 0, 0, 0]
        });
        scf.extend([0, 0, 0, 2, 40, 10, 20, 30, b'R', 1, 2, 3]);
        scf.extend(b"X=Y\n\0");
        scf.extend([1, 2]);
        let entries = inspect("trace.scf", &scf, Format::Scf);
        assert!(
            matches!(&entries[1], Entry::ScfTrace { base: b'A', samples } if samples == &[250, 4, 6])
        );
        assert!(
            matches!(&entries[5], Entry::ScfBase(base) if base.peak_index == 2 && base.probabilities == [40,10,20,30] && base.symbol == b'R')
        );
        assert!(matches!(&entries[7], Entry::ScfPrivate(bytes) if bytes == &[1, 2]));
    }
}

fn put(data: &mut [u8], offset: usize, value: u32) {
    data[offset..offset + 4].copy_from_slice(&value.to_be_bytes());
}

#[test]
fn bigwig_reads_indexed_intervals_and_summary_from_ucsc_fixture() {
    let entries = inspect(
        "coverage.bw",
        include_bytes!("fixtures/coverage.bw"),
        Format::BigWig,
    );
    assert!(matches!(&entries[0], Entry::BigWigInfo(info) if info.chrom_info.len() == 2));
    assert!(matches!(&entries[1], Entry::BigWigSummary(summary)
        if summary.bases_covered == 10 && summary.min_val == -2.0 && summary.max_val == 1.5));
    let intervals: Vec<_> = entries
        .iter()
        .filter_map(|entry| match entry {
            Entry::Coverage(value) => {
                Some((value.reference.as_str(), value.range.clone(), value.value))
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        intervals,
        [
            ("chrA", 2..5, 1.5),
            ("chrA", 10..14, -2.0),
            ("chrB", 0..3, 0.25)
        ]
    );
}

#[test]
fn spreadsheet_package_parts_are_accessible_without_extraction() {
    let dir = TempDir::new().unwrap();
    let path = write(&dir, "extensionless", include_bytes!("fixtures/cells.xlsx"));
    let cancel = AtomicBool::new(false);
    let doc = import(&path, Limits::default(), &cancel).unwrap();
    let part = "xl/worksheets/sheet1.xml";
    assert!(
        doc.read_workbook_part(part, &cancel)
            .unwrap()
            .starts_with(b"<worksheet")
    );
    let mut merge = false;
    doc.visit_workbook_xml(part, &cancel, |event| {
        if let quick_xml::events::Event::Empty(tag) = event {
            if tag.name().as_ref() == "mergeCell" {
                merge = tag
                    .try_get_attribute("ref")
                    .unwrap()
                    .unwrap()
                    .value
                    .as_ref()
                    == "A1:B1";
            }
        }
        Ok(())
    })
    .unwrap();
    assert!(merge);
}

#[test]
fn ods_keeps_cell_values_and_formulas() {
    let entries = inspect(
        "sample.ods",
        include_bytes!("fixtures/cells.ods"),
        Format::Workbook,
    );
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::Sheet(sheet) if sheet.name == "Sample"))
    );
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::SheetValues(values)
        if values.get_value((0,0)) == Some(&calamine::Data::String("sample".into()))
        && values.get_value((0,1)) == Some(&calamine::Data::Float(6.0))))
    );
    assert!(
        entries
            .iter()
            .any(|entry| matches!(entry, Entry::SheetFormulas(formulas)
        if formulas.get_value((0,1)).is_some_and(|formula| formula.contains("2*3"))))
    );
}

#[test]
fn table_row_limit_counts_source_bytes_and_can_cross_parser_buffers() {
    let dir = TempDir::new().unwrap();
    let mut bytes = b"\"".to_vec();
    bytes.extend(std::iter::repeat_n(b'y', 128 * 1024));
    bytes.extend(b"\",z\n");
    let path = write(&dir, "large.csv", &bytes);
    let limits = Limits {
        item_bytes: 4096,
        ..Limits::default()
    };
    assert!(import(&path, limits, &AtomicBool::new(false)).is_err());
    let entries = inspect_path(path, Format::Csv);
    assert!(matches!(&entries[0], Entry::TableRow(row)
        if row.get(0).is_some_and(|field| field.len() == 128 * 1024) && row.get(1) == Some(&b"z"[..])));
}

#[test]
fn gtf_keeps_repeated_attributes_and_inline_comments() {
    let entries = inspect(
        "features.gtf",
        b"# source\n\nchr\tsrc\tCDS\t1\t5\t.\t+\t0\tgene_id \"g#1\"; tag \"A\"; tag \"B\"; # feature\n",
        Format::Gtf,
    );
    let Entry::Feature(feature) = &entries[1] else {
        panic!("Expected a feature.");
    };
    assert_eq!(feature.range, 0..5);
    assert_eq!(feature.attributes[0].values, [b"g#1".to_vec()]);
    assert_eq!(feature.attributes[1].values, [b"A".to_vec(), b"B".to_vec()]);
    assert_eq!(feature.comment.as_deref(), Some(&b" feature"[..]));
}

#[test]
fn malformed_gtf_returns_error() {
    let dir = TempDir::new().unwrap();
    let path = write(
        &dir,
        "invalid.gtf",
        b"chr\tsrc\tCDS\t1\t5\t.\t+\t0\tgene_id \"invalid;\n",
    );
    assert!(import(&path, Limits::default(), &AtomicBool::new(false)).is_err());
}
