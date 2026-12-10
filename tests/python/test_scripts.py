"""Unit tests for bin/ helpers: variant ID matching, sample lists, joining, summing."""
import pandas as pd
import pytest

import apply_pgs_input
import cat_plink_score_outputs
import clean_sample_list
import join_score_files

PVAR = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t10\trs10\tA\tC\nchr1\t20\trs20\tG\tT\nchr2\t10\trs99\tA\tG\n'
SCORE = 'CHR\tPOS\tID\tA1\tA2\tPGS\n1\t10\tchr1:10\tC\tA\t0.5\n1\t20\tchr1:20\tG\tT\t0.25\n1\t30\tchr1:30\tA\tC\t1\n2\t10\tchr2:10\tG\tA\t2\n'
COLS = ['--chr_col', 'CHR', '--pos_col', 'POS', '--id_col', 'ID', '--a1_col', 'A1', '--a2_col', 'A2', '--pgs_col', 'PGS']


def run_apply(tmp_path, pop_fmt, score_fmt, var_text=PVAR, flag='pfile', ext='pvar'):
    (tmp_path / f'p.{ext}').write_text(var_text)
    (tmp_path / 's.txt').write_text(SCORE)
    out = tmp_path / 'out.txt'
    apply_pgs_input.main(['--val_pop', 'POP', '--ancestry', 'EUR', '--pheno', 'LDL', '--plink_flag', flag,
                          '--var_files', str(tmp_path / f'p.{ext}'), '--pop_id_format', pop_fmt,
                          '--score_id_format', score_fmt, '--score_file', str(tmp_path / 's.txt'),
                          '--out', str(out)] + COLS)
    return pd.read_csv(out, sep='\t')


def test_remap_matches_both_allele_orders_and_keeps_weights(tmp_path):
    df = run_apply(tmp_path, 'RSID', 'chr@:#')
    assert list(df.columns) == ['ID', 'ALLELE', 'EUR.LDL.SCORE']
    # forward (effect = ALT), backward (effect = REF: weight and allele kept), unmatched, chr2
    assert df['ID'].tolist() == ['rs10', 'rs20', 'chr1:30', 'rs99']
    assert df['ALLELE'].tolist() == ['C', 'G', 'A', 'G']
    assert df['EUR.LDL.SCORE'].tolist() == [0.5, 0.25, 1.0, 2.0]


def test_same_format_keeps_ids(tmp_path):
    df = run_apply(tmp_path, 'chr@:#', 'chr@:#')
    assert df['ID'].tolist() == ['chr1:10', 'chr1:20', 'chr1:30', 'chr2:10']


def test_remap_from_bim(tmp_path):
    bim = '1\trs10\t0\t10\tC\tA\n1\trs20\t0\t20\tT\tG\n'
    df = run_apply(tmp_path, 'RSID', 'chr@:#', var_text=bim, flag='bfile', ext='bim')
    assert df['ID'].tolist()[:3] == ['rs10', 'rs20', 'chr1:30']


@pytest.mark.parametrize('psam, expected', [
    ('#FID\tIID\tSEX\nf1\ts1\t1\nf2\ts2\t2\nf3\ts3\t1\n', 'f1\ts1\nf3\ts3\n'),
    ('#IID\tSEX\ns1\t1\ns2\t2\ns3\t1\n', 's1\ns3\n'),
    ('f1 s1 0 0 1 -9\nf2 s2 0 0 2 -9\nf3 s3 0 0 1 -9\n', 'f1\ts1\nf3\ts3\n'),
])
def test_clean_sample_list_psam_layouts(tmp_path, psam, expected):
    (tmp_path / 'p.psam').write_text(psam)
    (tmp_path / 'keep.txt').write_text('#FID\tIID\nx\ts1\nx\ts3\nx\tnot_there\n')
    out = tmp_path / 'out.txt'
    clean_sample_list.main(['--val_pop', 'P', '--sample_list', str(tmp_path / 'keep.txt'), '--id_col', 'IID',
                            '--delim', '\\t', '--fam_psam', str(tmp_path / 'p.psam'), '--out', str(out)])
    assert out.read_text() == expected


def test_clean_sample_list_numeric_column_no_header(tmp_path):
    (tmp_path / 'p.psam').write_text('#IID\tSEX\ns1\t1\ns2\t2\n')
    (tmp_path / 'keep.csv').write_text('a,s2\n')
    out = tmp_path / 'out.txt'
    clean_sample_list.main(['--val_pop', 'P', '--sample_list', str(tmp_path / 'keep.csv'), '--id_col', '1',
                            '--delim', ',', '--fam_psam', str(tmp_path / 'p.psam'), '--out', str(out)])
    assert out.read_text() == 's2\n'


def test_join_fills_zero_and_keeps_both_alleles(tmp_path):
    (tmp_path / 'a.txt').write_text('ID\tALLELE\tA.X.SCORE\nrs1\tC\t0.5\nrs2\tG\t1\n')
    (tmp_path / 'b.txt').write_text('ID\tALLELE\tB.X.SCORE\nrs1\tA\t2\n')
    out = tmp_path / 'j.txt'
    join_score_files.main(['--val_pop', 'P', '--inputs', str(tmp_path / 'b.txt'), str(tmp_path / 'a.txt'), '--out', str(out)])
    df = pd.read_csv(out, sep='\t')
    assert list(df.columns) == ['ID', 'ALLELE', 'A.X.SCORE', 'B.X.SCORE']
    assert df.values.tolist() == [['rs1', 'A', 0.0, 2.0], ['rs1', 'C', 0.5, 0.0], ['rs2', 'G', 1.0, 0.0]]


def test_cat_sums_chromosomes_and_averages(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    head = '#FID\tIID\tALLELE_CT\tNAMED_ALLELE_DOSAGE_SUM\tA.X.SCORE_SUM\n'
    (tmp_path / 'c1.sscore').write_text(head + 's1\ts1\t4\t2\t1.0\n')
    (tmp_path / 'c2.sscore').write_text(head + 's1\ts1\t2\t1\t0.5\n')
    (tmp_path / 'c1.vars').write_text('rs2\n')
    (tmp_path / 'c2.vars').write_text('rs1\n')
    cat_plink_score_outputs.main(['--val_pop', 'P', '--score_files', 'c1.sscore', 'c2.sscore',
                                  '--variant_lists', 'c1.vars', 'c2.vars'])
    df = pd.read_csv('P.all_computed_PGS_scores.txt', sep='\t')
    assert list(df.columns) == ['#FID', 'IID', 'ALLELE_CT', 'NAMED_ALLELE_DOSAGE_SUM', 'A.X.SCORE_AVG', 'A.X.SCORE_SUM']
    assert df.iloc[0].tolist()[2:] == [6, 3, 0.25, 1.5]
    assert open('P.all_computed_PGS_scores.variant_list.txt').read() == 'Variant_ID\nrs1\nrs2\n'
