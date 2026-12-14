#!/usr/bin/env python3

import os
import shutil
import logging
import subprocess
from collections import defaultdict
from . import gtf_parser

try:
    from . import utils
except ImportError:
    import utils

MIN_OVERLAP_BP = 30

_step_stats = defaultdict(dict)
_multi_exon_te_set = set()
_te_to_gene_map = defaultdict(set)


def safe_run_bedtools_sort(bed_in, bed_out):
    if not os.path.exists(bed_in) or os.path.getsize(bed_in) == 0:
        open(bed_out, "w").close()
        return
    
    proc = subprocess.run(["bedtools", "sort", "-i", bed_in], 
                         capture_output=True, text=True, check=False)
    
    if proc.returncode == 0:
        with open(bed_out, "w") as fo:
            fo.write(proc.stdout)
    else:
        lines = []
        with open(bed_in) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) >= 3:
                    try:
                        int(parts[1]), int(parts[2])
                        lines.append(parts)
                    except ValueError:
                        continue
        lines.sort(key=lambda x: (x[0], int(x[1]), int(x[2])))
        with open(bed_out, "w") as fo:
            fo.write("\n".join("\t".join(row) for row in lines) + "\n")

def merge_intervals(intervals):
    if not intervals:
        return []
    intervals.sort(key=lambda x: x[0])
    merged = []
    for start, end in intervals:
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return merged

def read_cnt_table(path):
    if not os.path.exists(path):
        return [], {}
    
    with open(path) as f:
        lines = f.readlines()
    
    gene_lines, te_dict = [], {}
    idx = 1 if lines and lines[0].startswith("gene/TE") else 0
    if idx == 1:
        gene_lines.append(lines[0].rstrip("\n"))
    
    for ln in lines[idx:]:
        if not (ln := ln.strip()):
            continue
        parts = ln.split("\t")
        if len(parts) != 2:
            continue
        
        name, val = parts
        try:
            val = int(val)
        except:
            val = 0
        
        if ":" in name:
            te_dict[name] = val
        else:
            gene_lines.append(ln)
    
    return gene_lines, te_dict

def write_cnt_table(path, gene_lines, te_dict):
    with open(path, "w") as f:
        if gene_lines:
            f.write("\n".join(gene_lines) + "\n")
        for t in sorted(te_dict):
            f.write(f"{t}\t{te_dict[t]}\n")

def remove_tes(te_counts, remove_set):
    return {r: te_counts.pop(r) for r in remove_set if r in te_counts}


def _get_non_te_keyword_set(config):
    te_class_opts = config.get('te_classification_options')
    if not isinstance(te_class_opts, dict):
        raise utils.PipelineError("Missing required config section: te_classification_options")

    keywords = te_class_opts.get('unknown_satellite_keywords')
    if not isinstance(keywords, list) or not keywords:
        raise utils.PipelineError(
            "Missing required config key: te_classification_options.unknown_satellite_keywords"
        )

    normalized = set()
    for kw in keywords:
        if not isinstance(kw, str) or not kw.strip():
            raise utils.PipelineError(
                "Invalid value for 'te_classification_options.unknown_satellite_keywords': expected a non-empty list of strings"
            )
        normalized.add(kw.strip().lower())

    if not normalized:
        raise utils.PipelineError(
            "Invalid value for 'te_classification_options.unknown_satellite_keywords': expected a non-empty list of strings"
        )

    return normalized


def _extract_te_class_tokens(te_name):
    parts = [part.strip().lower() for part in str(te_name).split(':') if part.strip()]
    if len(parts) >= 3:
        return parts[2:]
    if len(parts) == 2:
        return parts[1:]
    return []


def _is_non_te_locus(te_name, excluded_keywords):
    if not excluded_keywords:
        raise utils.PipelineError("Empty exclusion keyword set for non-TE filtering")
    class_tokens = _extract_te_class_tokens(te_name)
    return any(token in excluded_keywords for token in class_tokens)

def record_step_stats(sample, step_name, before_ct, removed_ct, after_ct):
    _step_stats[sample][step_name] = (before_ct, removed_ct, after_ct)

def load_te_locations(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"TE locations file not found: {path}")
    
    te_dict = {}
    with open(path) as f:
        for line in f:
            if not (line := line.strip()) or line.startswith(("TE", "chrom")):
                continue
            parts = line.split()
            if len(parts) != 2:
                continue
            
            te_name, coord = parts
            try:
                chrom, rng, strand = coord.split(":")
                st, en = map(int, rng.split("-"))
                te_dict[te_name] = (chrom, st, en, strand)
            except:
                continue
    return te_dict

def build_ref_gene_map(ref_gtf_path):
    logging.info(f"Building reference gene map from: {ref_gtf_path}")
    gene_map = {record['gene_name']: record['gene_type'] 
                for record in gtf_parser.read_gtf(ref_gtf_path, features=['gene'])
                if record.get('gene_name') and record.get('gene_type')}
    logging.info(f"Built map for {len(gene_map)} unique gene names.")
    
    return gene_map

def get_transcript_support(gffcompare_gtf_path, ref_gene_map):
    pc_supported = set()
    lnc_supported = set()
    all_supported = set()
    
    if not os.path.exists(gffcompare_gtf_path) or os.path.getsize(gffcompare_gtf_path) == 0:
        logging.warning(f"Gffcompare GTF not found or empty at {gffcompare_gtf_path}")
        return pc_supported, lnc_supported, all_supported

    logging.info(f"Getting transcript support from: {gffcompare_gtf_path}")
    logging.info(f"Reference gene map has {len(ref_gene_map)} genes")
    
    lncrna_keywords = {'lncrna', 'lincrna', 'ncrna', 'processed_pseudogene'}
    
    # include transcripts that actually share exons with reference genes based on class_code
    exon_sharing_class_codes = {'=', 'c', 'j', 'k'}
    non_exon_sharing_class_codes = {'i', 'u', 'x', 'p', 's', 'e', 'o'}
    
    total_transcripts = 0
    no_tid = 0
    no_gene_name = 0
    no_class_code = 0
    not_in_ref_map = 0
    non_sharing_class = 0
    not_exon_sharing_class = 0
    added_pc = 0
    added_lnc = 0
    added_all = 0

    for record in gtf_parser.read_gtf(gffcompare_gtf_path, features=['transcript']):
        total_transcripts += 1
        tid = record.get('transcript_id')
        
        attrs = record.get('attributes', {})
        
        gene_name = attrs.get('cmp_ref_gene') or record.get('gene_name')
        class_code = attrs.get('class_code')
        
        if not tid:
            no_tid += 1
            continue
        if not gene_name or gene_name == '-':
            no_gene_name += 1
            continue
        if gene_name not in ref_gene_map:
            not_in_ref_map += 1
            if total_transcripts <= 10:
                logging.debug(f"Transcript {tid}: gene_name/cmp_ref_gene '{gene_name}' not in ref_gene_map")
            continue
        
        if not class_code:
            no_class_code += 1
            logging.debug(f"Skipping {tid}: no class_code attribute (not gffcompare-annotated)")
            continue
            
        if class_code in non_exon_sharing_class_codes:
            non_sharing_class += 1
            if total_transcripts <= 10:
                logging.debug(f"Skipping {tid}: class_code '{class_code}' does not share exons (gene: {gene_name})")
            continue
        
        if class_code not in exon_sharing_class_codes:
            not_exon_sharing_class += 1
            if total_transcripts <= 10:
                logging.debug(f"Skipping {tid}: class_code '{class_code}' not in exon-sharing set (gene: {gene_name})")
            continue
        
        ref_type = ref_gene_map[gene_name]
        all_supported.add(tid)
        added_all += 1
        if 'protein_coding' in ref_type:
            pc_supported.add(tid)
            added_pc += 1
        elif any(kw in ref_type.lower() for kw in lncrna_keywords):
            lnc_supported.add(tid)
            added_lnc += 1

    logging.info(f"Transcript filtering stats:")
    logging.info(f"  Total transcripts: {total_transcripts}")
    logging.info(f"  No transcript_id: {no_tid}")
    logging.info(f"  No gene_name: {no_gene_name}")
    logging.info(f"  No class_code: {no_class_code}")
    logging.info(f"  gene_name not in ref_map: {not_in_ref_map}")
    logging.info(f"  Non-exon-sharing class_code (i,u,x,p,s): {non_sharing_class}")
    logging.info(f"  class_code not in exon-sharing set: {not_exon_sharing_class}")
    logging.info(f"  Added to PC-supported: {added_pc}")
    logging.info(f"  Added to lncRNA-supported: {added_lnc}")
    logging.info(f"  Added to all-supported (any biotype): {added_all}")
    
    logging.info(f"Found {len(pc_supported)} PC, {len(lnc_supported)} lncRNA, {len(all_supported)} total transcripts (exon-sharing only)")
    return pc_supported, lnc_supported, all_supported

def generate_intron_bed(gtf_path, output_bed_path):
    logging.info(f"Generating intron BED from {gtf_path}")
    exons_by_transcript = defaultdict(list)
    for record in gtf_parser.read_gtf(gtf_path, features=['exon']):
        if tid := record.get('transcript_id'):
            exons_by_transcript[tid].append(record)

    with open(output_bed_path, "w") as f_out:
        for tid, exons in exons_by_transcript.items():
            if len(exons) < 2:
                continue
            exons.sort(key=lambda x: x['start'])
            gene_name = exons[0].get('gene_name') or 'unknown'
            for i in range(len(exons) - 1):
                intron_start, intron_end = exons[i]['end'], exons[i+1]['start'] - 1
                if intron_start < intron_end:
                    f_out.write(f"{exons[i]['seqname']}\t{intron_start}\t{intron_end}\t"
                              f"{gene_name}|{tid}_intron_{i+1}\t0\t{exons[i]['strand']}\n")
    logging.info(f"Intron BED written to {output_bed_path}")

def build_rrna_bed(ref_gtf_path, custom_rrna_gtf_path, out_bed_path):
    all_rrna_coords = []
    
    for gtf_path in [ref_gtf_path, custom_rrna_gtf_path]:
        if gtf_path and os.path.exists(gtf_path) and os.path.getsize(gtf_path) > 0:
            all_rrna_coords.extend(gtf_parser.get_rrna_coordinates(gtf_path))
    
    if not all_rrna_coords:
        logging.warning("No rRNA coordinates found")
        open(out_bed_path, "w").close()
        return
    
    unique_coords = sorted(set(all_rrna_coords))
    temp_bed = out_bed_path + ".tmp"
    with open(temp_bed, "w") as fo:
        for chrom, start, end in unique_coords:
            fo.write(f"{chrom}\t{start}\t{end}\n")
    
    safe_run_bedtools_sort(temp_bed, out_bed_path)
    os.remove(temp_bed)
    logging.info(f"Created rRNA BED: {out_bed_path} with {len(unique_coords)} entries")

def merge_two_beds(bed1, bed2, out_bed):
    if not any(os.path.exists(b) and os.path.getsize(b) > 0 for b in [bed1, bed2]):
        open(out_bed, "w").close()
        return
    
    tmpcat = out_bed + ".cat"
    with open(tmpcat, "w") as fo:
        for bed in [bed1, bed2]:
            if os.path.exists(bed) and os.path.getsize(bed) > 0:
                with open(bed) as f:
                    fo.write(f.read())
    
    sorted_tmp = tmpcat + ".sorted"
    safe_run_bedtools_sort(tmpcat, sorted_tmp)
    
    merged = subprocess.run(["bedtools", "merge", "-i", sorted_tmp],
                          capture_output=True, text=True, check=True)
    with open(out_bed, "w") as f:
        f.write(merged.stdout)
    
    for f in [tmpcat, sorted_tmp]:
        if os.path.exists(f):
            os.remove(f)

def build_ref_gene_boundaries(ref_gtf_path):
    logging.info(f"Building reference gene boundaries from: {ref_gtf_path}")
    gene_bounds = {}
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['gene']):
        gid = record.get('gene_id')
        if not gid:
            continue
        if gid not in gene_bounds:
            gene_bounds[gid] = {
                'chrom': record['seqname'],
                'start': record['start'],
                'end': record['end'],
                'strand': record['strand'],
                'gene_name': record.get('gene_name', gid)
            }
        else:
            gene_bounds[gid]['start'] = min(gene_bounds[gid]['start'], record['start'])
            gene_bounds[gid]['end'] = max(gene_bounds[gid]['end'], record['end'])
    if not gene_bounds:
        logging.info("No gene features found, inferring from exon/transcript features")
        for record in gtf_parser.read_gtf(ref_gtf_path):
            gid = record.get('gene_id')
            if not gid:
                continue
            if gid not in gene_bounds:
                gene_bounds[gid] = {
                    'chrom': record['seqname'],
                    'start': record['start'],
                    'end': record['end'],
                    'strand': record['strand'],
                    'gene_name': record.get('gene_name', gid)
                }
            else:
                gene_bounds[gid]['start'] = min(gene_bounds[gid]['start'], record['start'])
                gene_bounds[gid]['end'] = max(gene_bounds[gid]['end'], record['end'])
    logging.info(f"Built boundaries for {len(gene_bounds)} genes")
    return gene_bounds

def build_continuous_3utr_territories(ref_gtf_path, assembly_gtf_path, output_bed_path):
    logging.info("Building continuous 3'UTR territories from reference GTF")

    tid_to_gene = {}
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['transcript']):
        tid = record.get('transcript_id')
        gene = record.get('gene_name')
        if tid and gene:
            tid_to_gene[tid] = gene

    transcript_cds = defaultdict(lambda: {
        'chr': None, 'strand': None,
        'min_cds_start': float('inf'), 'max_cds_end': float('-inf')
    })
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['cds', 'CDS']):
        tid = record.get('transcript_id')
        if not tid:
            continue
        bounds = transcript_cds[tid]
        if bounds['chr'] is None:
            bounds['chr'] = record['seqname']
            bounds['strand'] = record['strand']
        bounds['min_cds_start'] = min(bounds['min_cds_start'], record['start'])
        bounds['max_cds_end'] = max(bounds['max_cds_end'], record['end'])

    transcript_boundaries = defaultdict(lambda: {'start': float('inf'), 'end': float('-inf')})
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['exon']):
        tid = record.get('transcript_id')
        if not tid:
            continue
        tb = transcript_boundaries[tid]
        tb['start'] = min(tb['start'], record['start'])
        tb['end'] = max(tb['end'], record['end'])

    utr3_by_tid = defaultdict(list)
    utr3_meta = {}
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['utr', 'UTR']):
        tid = record.get('transcript_id')
        if not tid or tid not in transcript_cds:
            continue
        cds_info = transcript_cds[tid]
        if cds_info['min_cds_start'] == float('inf'):
            continue
        strand = record['strand']
        is_3utr = False
        if strand == '+':
            if record['start'] > cds_info['max_cds_end'] and record['end'] == transcript_boundaries[tid]['end']:
                is_3utr = True
        elif strand == '-':
            if record['end'] < cds_info['min_cds_start'] and record['start'] == transcript_boundaries[tid]['start']:
                is_3utr = True
        if is_3utr:
            utr3_by_tid[tid].append((record['start'] - 1, record['end']))
            utr3_meta[tid] = {
                'chrom': record['seqname'],
                'strand': strand
            }

    territories = {}
    for tid, intervals in utr3_by_tid.items():
        if not intervals:
            continue
        merged = merge_intervals([(s, e) for s, e in intervals])
        block_start = min(s for s, e in merged)
        block_end = max(e for s, e in merged)
        gene = tid_to_gene.get(tid, tid)
        territories[tid] = {
            'chrom': utr3_meta[tid]['chrom'],
            'start': block_start,
            'end': block_end,
            'strand': utr3_meta[tid]['strand'],
            'gene_name': gene
        }

    logging.info(f"Built {len(territories)} continuous 3'UTR territory blocks from reference")

    if assembly_gtf_path and os.path.exists(assembly_gtf_path):
        logging.info(f"Extending 3'UTR territories with assembly evidence from {assembly_gtf_path}")

        asm_exons = []
        for record in gtf_parser.read_gtf(assembly_gtf_path, features=['exon']):
            tid = record.get('transcript_id')
            if tid:
                asm_exons.append({
                    'chrom': record['seqname'],
                    'start': record['start'] - 1,
                    'end': record['end'],
                    'tid': tid,
                    'strand': record['strand']
                })

        utr3_bed_tmp = output_bed_path + ".utr3_tmp.bed"
        with open(utr3_bed_tmp, "w") as fo:
            for tid, terr in territories.items():
                fo.write(f"{terr['chrom']}\t{terr['start']}\t{terr['end']}\t{tid}\t0\t{terr['strand']}\n")

        asm_bed_tmp = output_bed_path + ".asm_exons_tmp.bed"
        with open(asm_bed_tmp, "w") as fo:
            for ex in asm_exons:
                fo.write(f"{ex['chrom']}\t{ex['start']}\t{ex['end']}\t{ex['tid']}\t0\t{ex['strand']}\n")

        utr3_bed_s = utr3_bed_tmp + ".sorted"
        asm_bed_s = asm_bed_tmp + ".sorted"
        safe_run_bedtools_sort(utr3_bed_tmp, utr3_bed_s)
        safe_run_bedtools_sort(asm_bed_tmp, asm_bed_s)

        proc = subprocess.run(
            ["bedtools", "intersect", "-wo", "-s", "-a", utr3_bed_s, "-b", asm_bed_s],
            capture_output=True, text=True)

        if proc.returncode == 0 and proc.stdout:
            for line in proc.stdout.strip().split("\n"):
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) < 13:
                    continue
                ref_tid = parts[3]
                strand = parts[5]
                asm_exon_start = int(parts[7])
                asm_exon_end = int(parts[8])
                if ref_tid in territories:
                    if strand == '+':
                        territories[ref_tid]['end'] = max(territories[ref_tid]['end'], asm_exon_end)
                    else:
                        territories[ref_tid]['start'] = min(territories[ref_tid]['start'], asm_exon_start)

        for f in [utr3_bed_tmp, asm_bed_tmp, utr3_bed_s, asm_bed_s]:
            if os.path.exists(f):
                os.remove(f)

        logging.info("Finished extending 3'UTR territories with assembly evidence")

    with open(output_bed_path, "w") as fo:
        for tid, terr in territories.items():
            fo.write(f"{terr['chrom']}\t{terr['start']}\t{terr['end']}\t{terr['gene_name']}|{tid}\t0\t{terr['strand']}\n")

    sorted_tmp = output_bed_path + ".sorted_tmp"
    safe_run_bedtools_sort(output_bed_path, sorted_tmp)
    shutil.move(sorted_tmp, output_bed_path)
    logging.info(f"Wrote continuous 3'UTR territories to {output_bed_path}")

def build_continuous_5utr_territories(ref_gtf_path, output_bed_path):
    logging.info("Building continuous 5'UTR territories from reference GTF")

    tid_to_gene = {}
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['transcript']):
        tid = record.get('transcript_id')
        gene = record.get('gene_name')
        if tid and gene:
            tid_to_gene[tid] = gene

    transcript_cds = defaultdict(lambda: {
        'chr': None, 'strand': None,
        'min_cds_start': float('inf'), 'max_cds_end': float('-inf')
    })
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['cds', 'CDS']):
        tid = record.get('transcript_id')
        if not tid:
            continue
        bounds = transcript_cds[tid]
        if bounds['chr'] is None:
            bounds['chr'] = record['seqname']
            bounds['strand'] = record['strand']
        bounds['min_cds_start'] = min(bounds['min_cds_start'], record['start'])
        bounds['max_cds_end'] = max(bounds['max_cds_end'], record['end'])

    utr5_by_tid = defaultdict(list)
    utr5_meta = {}
    for record in gtf_parser.read_gtf(ref_gtf_path, features=['utr', 'UTR']):
        tid = record.get('transcript_id')
        if not tid or tid not in transcript_cds:
            continue
        cds_info = transcript_cds[tid]
        if cds_info['min_cds_start'] == float('inf'):
            continue
        strand = record['strand']
        is_5utr = False
        if strand == '+':
            if record['end'] < cds_info['min_cds_start']:
                is_5utr = True
        elif strand == '-':
            if record['start'] > cds_info['max_cds_end']:
                is_5utr = True
        if is_5utr:
            utr5_by_tid[tid].append((record['start'] - 1, record['end']))
            utr5_meta[tid] = {
                'chrom': record['seqname'],
                'strand': strand
            }

    territories = {}
    for tid, intervals in utr5_by_tid.items():
        if not intervals:
            continue
        merged = merge_intervals([(s, e) for s, e in intervals])
        block_start = min(s for s, e in merged)
        block_end = max(e for s, e in merged)
        gene = tid_to_gene.get(tid, tid)
        territories[tid] = {
            'chrom': utr5_meta[tid]['chrom'],
            'start': block_start,
            'end': block_end,
            'strand': utr5_meta[tid]['strand'],
            'gene_name': gene
        }

    logging.info(f"Built {len(territories)} continuous 5'UTR territory blocks from reference")

    with open(output_bed_path, "w") as fo:
        for tid, terr in territories.items():
            fo.write(f"{terr['chrom']}\t{terr['start']}\t{terr['end']}\t{terr['gene_name']}|{tid}\t0\t{terr['strand']}\n")

    sorted_tmp = output_bed_path + ".sorted_tmp"
    safe_run_bedtools_sort(output_bed_path, sorted_tmp)
    shutil.move(sorted_tmp, output_bed_path)
    logging.info(f"Wrote continuous 5'UTR territories to {output_bed_path}")

def generate_annotation_beds(ref_gtf_path, out_prefix_path, assembly_gtf_path=None):
    output_paths = {
        'pc': f"{out_prefix_path}.exons_pc.bed",
        'lncrna': f"{out_prefix_path}.exons_lncrna.bed",
        'utr5': f"{out_prefix_path}.5utr.bed",
        'utr3': f"{out_prefix_path}.3utr.bed"
    }

    utr3_output = output_paths.pop('utr3')
    utr5_output = output_paths.pop('utr5')
    gtf_parser.extract_features_to_bed(ref_gtf_path, output_paths)
    output_paths['utr3'] = utr3_output
    output_paths['utr5'] = utr5_output

    build_continuous_3utr_territories(ref_gtf_path, assembly_gtf_path, utr3_output)
    build_continuous_5utr_territories(ref_gtf_path, utr5_output)

    for bed in [output_paths['pc'], output_paths['lncrna']]:
        if os.path.exists(bed) and os.path.getsize(bed) > 0:
            sorted_bed = bed + ".sorted_tmp"
            safe_run_bedtools_sort(bed, sorted_bed)
            shutil.move(sorted_bed, bed)

def detect_readthrough_transcripts(ref_gtf, asm_gtf, te_dict, te_global, out_dir,
                                   pc_supported_transcripts=None, multi_exon_tids=None):
    readthrough_te_set = set()
    overhangs_bed = os.path.join(out_dir, "readthrough_overhangs.bed")

    if not asm_gtf or not os.path.exists(asm_gtf) or os.path.getsize(asm_gtf) == 0:
        logging.warning("Assembly GTF not found, skipping readthrough detection")
        open(overhangs_bed, "w").close()
        return readthrough_te_set

    logging.info("Starting deterministic readthrough detection")

    gene_bounds = build_ref_gene_boundaries(ref_gtf)

    genes_by_chrom_strand = defaultdict(list)
    for gid, gb in gene_bounds.items():
        genes_by_chrom_strand[(gb['chrom'], gb['strand'])].append(
            (gb['start'], gb['end'], gid))
    for key in genes_by_chrom_strand:
        genes_by_chrom_strand[key].sort()

    asm_transcripts = defaultdict(lambda: {"chr": None, "strand": None, "start": float('inf'), "end": float('-inf')})
    asm_exons = defaultdict(list)
    for record in gtf_parser.read_gtf(asm_gtf, features=['transcript']):
        tid = record.get('transcript_id')
        if not tid:
            continue
        asm_transcripts[tid].update({
            "chr": record['seqname'], "strand": record['strand'],
            "start": record['start'], "end": record['end']
        })
    for record in gtf_parser.read_gtf(asm_gtf, features=['exon']):
        tid = record.get('transcript_id')
        if tid:
            asm_exons[tid].append((record['start'], record['end']))

    flagged_overhangs = []
    chimeric_count = 0
    intergenic_count = 0

    for tid, tx in asm_transcripts.items():
        tx_chrom = tx['chr']
        tx_strand = tx['strand']
        tx_start = tx['start']
        tx_end = tx['end']
        if tx_chrom is None:
            continue

        same_strand_genes = genes_by_chrom_strand.get((tx_chrom, tx_strand), [])
        overlapping_genes = []
        for g_start, g_end, gid in same_strand_genes:
            if g_start <= tx_end and g_end >= tx_start:
                overlapping_genes.append((g_start, g_end, gid))
            elif g_start > tx_end:
                break

        if len(overlapping_genes) >= 2:
            chimeric_count += 1
            primary_gene = max(overlapping_genes, key=lambda g: min(g[1], tx_end) - max(g[0], tx_start))
            pg_start, pg_end, pg_id = primary_gene
            if tx_strand == '+':
                overhang_start = pg_end
                overhang_end = tx_end
            else:
                overhang_start = tx_start - 1
                overhang_end = pg_start - 1
            if overhang_end > overhang_start:
                flagged_overhangs.append((tx_chrom, overhang_start, overhang_end, f"chimeric_{tid}", tx_strand))

        elif len(overlapping_genes) == 1:
            g_start, g_end, gid = overlapping_genes[0]
            has_downstream_extension = False
            if tx_strand == '+' and tx_end > g_end:
                has_downstream_extension = True
                overhang_start = g_end
                overhang_end = tx_end
            elif tx_strand == '-' and tx_start < g_start:
                has_downstream_extension = True
                overhang_start = tx_start - 1
                overhang_end = g_start - 1

            if has_downstream_extension:
                exons = sorted(asm_exons.get(tid, []))
                novel_spliced_exons_in_overhang = []
                for ex_s, ex_e in exons:
                    ex_s_bed = ex_s - 1
                    if tx_strand == '+':
                        if ex_s_bed >= overhang_start and ex_e <= overhang_end:
                            novel_spliced_exons_in_overhang.append((ex_s_bed, ex_e))
                    else:
                        if ex_s_bed >= overhang_start and ex_e <= overhang_end:
                            novel_spliced_exons_in_overhang.append((ex_s_bed, ex_e))

                if len(novel_spliced_exons_in_overhang) >= 2:
                    intergenic_count += 1
                    if overhang_end > overhang_start:
                        flagged_overhangs.append((tx_chrom, overhang_start, overhang_end, f"intergenic_{tid}", tx_strand))

    logging.info(f"Readthrough detection: {chimeric_count} chimeric, {intergenic_count} intergenic readthrough transcripts")

    with open(overhangs_bed, "w") as fo:
        for chrom, start, end, name, strand in flagged_overhangs:
            fo.write(f"{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\n")

    sorted_overhangs = overhangs_bed + ".sorted"
    safe_run_bedtools_sort(overhangs_bed, sorted_overhangs)
    shutil.move(sorted_overhangs, overhangs_bed)

    if not te_dict or os.path.getsize(overhangs_bed) == 0:
        logging.info("No readthrough overhangs or no active TEs to intersect")
        return readthrough_te_set

    te_bed = os.path.join(out_dir, "tmp_readthrough_tes.bed")
    with open(te_bed, "w") as fo:
        for fullte, c in te_dict.items():
            if c > 0 and (short_id := fullte.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short_id]
                fo.write(f"{ch}\t{st-1}\t{en}\t{fullte}\t0\t{strand}\n")

    te_bed_s = te_bed + ".sorted"
    safe_run_bedtools_sort(te_bed, te_bed_s)

    proc = subprocess.run(
        ["bedtools", "intersect", "-wo", "-a", te_bed_s, "-b", overhangs_bed],
        capture_output=True, text=True)

    if proc.returncode == 0 and proc.stdout:
        for line in proc.stdout.strip().split("\n"):
            if not line:
                continue
            sp = line.split("\t")
            if len(sp) < 13:
                continue
            try:
                overlap_len = int(sp[-1])
            except ValueError:
                continue
            if overlap_len >= MIN_OVERLAP_BP:
                readthrough_te_set.add(sp[3])

    for f in [te_bed, te_bed_s]:
        if os.path.exists(f):
            os.remove(f)

    logging.info(f"Identified {len(readthrough_te_set)} TEs in readthrough regions")
    return readthrough_te_set

def bedtools_intersect_utr_gene_aware(te_dict, bed_file, te_global, step_name, sample,
                                      min_overlap_bp=MIN_OVERLAP_BP):
    before_ct = sum(1 for v in te_dict.values() if v > 0)

    if not te_dict or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        record_step_stats(sample, step_name, before_ct, 0, before_ct)
        return set()

    tmp_bed = f"{bed_file}.tmpTE.{sample}.bed"
    with open(tmp_bed, "w") as fo:
        for full_te, cval in te_dict.items():
            if (short_te := full_te.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short_te]
                fo.write(f"{ch}\t{st-1}\t{en}\t{full_te}\t0\t{strand}\n")

    sorted_tmp = tmp_bed + ".sorted"
    safe_run_bedtools_sort(tmp_bed, sorted_tmp)
    os.remove(tmp_bed)

    proc = subprocess.run(["bedtools", "intersect", "-wo", "-a", sorted_tmp, "-b", bed_file],
                         capture_output=True, text=True)
    os.remove(sorted_tmp)

    if proc.returncode != 0:
        record_step_stats(sample, step_name, before_ct, 0, before_ct)
        return set()

    hits = set()
    for ln in proc.stdout.strip().split("\n"):
        if not ln:
            continue
        sp = ln.split("\t")
        if len(sp) < 13:
            continue

        try:
            overlap_len = int(sp[-1])
        except ValueError:
            continue

        if overlap_len >= min_overlap_bp:
            te_name = sp[3]
            te_short = te_name.split(":")[0]
            if te_short not in _multi_exon_te_set:
                continue
            utr_name_field = sp[9]
            utr_gene = utr_name_field.split("|")[0] if "|" in utr_name_field else None
            if utr_gene:
                te_genes = _te_to_gene_map.get(te_short)
                if te_genes and utr_gene not in te_genes:
                    continue
            hits.add(te_name)

    removed_ct_pos = sum(1 for x in hits if te_dict.get(x, 0) > 0)
    after_ct = before_ct - removed_ct_pos
    record_step_stats(sample, step_name, before_ct, removed_ct_pos, after_ct)
    return hits

def bedtools_intersect_TEnames(te_dict, bed_file, te_global, step_name, sample,
                               remove_if_hits=True, keep_if_hits=False, min_overlap_bp=MIN_OVERLAP_BP):
    before_ct = sum(1 for v in te_dict.values() if v > 0)
    
    if not te_dict or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
        record_step_stats(sample, step_name, before_ct, 0, before_ct)
        return set()
    
    tmp_bed = f"{bed_file}.tmpTE.{sample}.bed"
    with open(tmp_bed, "w") as fo:
        for full_te, cval in te_dict.items():
            if (short_te := full_te.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short_te]
                fo.write(f"{ch}\t{st-1}\t{en}\t{full_te}\t0\t{strand}\n")
    
    sorted_tmp = tmp_bed + ".sorted"
    safe_run_bedtools_sort(tmp_bed, sorted_tmp)
    os.remove(tmp_bed)
    
    proc = subprocess.run(["bedtools", "intersect", "-wo", "-a", sorted_tmp, "-b", bed_file],
                         capture_output=True, text=True)
    os.remove(sorted_tmp)
    
    if proc.returncode != 0:
        record_step_stats(sample, step_name, before_ct, 0, before_ct)
        return set()
    
    hits = set()
    for ln in proc.stdout.strip().split("\n"):
        if not ln:
            continue
        sp = ln.split("\t")
        if len(sp) < 10:
            continue
        
        try:
            overlap_len = int(sp[-1])
        except ValueError:
            continue
        
        if overlap_len >= min_overlap_bp:
            te_name = sp[3]
            if step_name not in ("step4_removeRef3utr", "step5_removeRef5utr") or te_name.split(":")[0] in _multi_exon_te_set:
                hits.add(te_name)
    
    to_remove = (set(te_dict.keys()) - hits) if keep_if_hits else hits
    removed_ct_pos = sum(1 for x in to_remove if te_dict.get(x, 0) > 0)
    after_ct = before_ct - removed_ct_pos
    record_step_stats(sample, step_name, before_ct, removed_ct_pos, after_ct)
    return to_remove

def identify_standalone_tes(merged_gtf_path, te_global_map, current_active_tes_dict,
                           out_dir_filtered, mono_exon_transcript_ids,
                           overlap_fraction_tx_threshold=0.80,
                           enable_standalone_te_length_filter=False,
                           standalone_te_length_ranges=None, **kwargs):
    standalone_te_set = set()
    
    if not all([merged_gtf_path, current_active_tes_dict, mono_exon_transcript_ids]):
        logging.warning("Missing inputs for standalone TE check")
        return standalone_te_set
    
    if not os.path.exists(merged_gtf_path) or os.path.getsize(merged_gtf_path) == 0:
        return standalone_te_set

    logging.info(f"Identifying standalone TEs (threshold: {overlap_fraction_tx_threshold})")

    mono_bed = os.path.join(out_dir_filtered, "tmp_mono_exonic.bed")
    with open(mono_bed, "w") as fo:
        for record in gtf_parser.read_gtf(merged_gtf_path, features=['exon']):
            if (tid := record.get('transcript_id')) and tid in mono_exon_transcript_ids:
                fo.write(f"{record['seqname']}\t{record['start']-1}\t{record['end']}\t"
                        f"{tid}\t0\t{record['strand']}\n")

    mono_bed_s = mono_bed + ".sorted"
    safe_run_bedtools_sort(mono_bed, mono_bed_s)
    os.remove(mono_bed)

    if not os.path.exists(mono_bed_s) or os.path.getsize(mono_bed_s) == 0:
        os.path.exists(mono_bed_s) and os.remove(mono_bed_s)
        return standalone_te_set

    te_bed = os.path.join(out_dir_filtered, "tmp_current_tes.bed")
    with open(te_bed, "w") as fo:
        for te_full, count in current_active_tes_dict.items():
            if count > 0 and (short_id := te_full.split(":")[0]) in te_global_map:
                ch, st, en, strand = te_global_map[short_id]
                fo.write(f"{ch}\t{st-1}\t{en}\t{te_full}\t0\t{strand}\n")

    te_bed_s = te_bed + ".sorted"
    safe_run_bedtools_sort(te_bed, te_bed_s)
    os.remove(te_bed)

    if not os.path.exists(te_bed_s) or os.path.getsize(te_bed_s) == 0:
        for f in [mono_bed_s, te_bed_s]:
            os.path.exists(f) and os.remove(f)
        return standalone_te_set

    overlaps_by_tx = defaultdict(list)
    proc = subprocess.run(["bedtools", "intersect", "-wo", "-a", mono_bed_s, "-b", te_bed_s],
                         capture_output=True, text=True, check=False)
    
    if proc.returncode == 0:
        for line in proc.stdout.strip().split("\n"):
            if not line.strip():
                continue
            sp = line.split("\t")
            if len(sp) < 13 or int(sp[12]) < MIN_OVERLAP_BP:
                continue
            
            tx_name = sp[3]
            tx_start, tx_end = int(sp[1]), int(sp[2])
            te_full = sp[9]
            te_start, te_end = int(sp[7]), int(sp[8])
            
            overlap_start = max(tx_start, te_start)
            overlap_end = min(tx_end, te_end)
            
            if overlap_end > overlap_start:
                overlaps_by_tx[tx_name].append({
                    "te_full_name": te_full,
                    "tx_len": tx_end - tx_start,
                    "overlap_coords": (overlap_start, overlap_end)
                })

    for tx_name, te_overlaps in overlaps_by_tx.items():
        if not te_overlaps:
            continue
        
        tx_len = te_overlaps[0]["tx_len"]
        if tx_len == 0:
            continue

        superfamily_contributions = defaultdict(list)
        for overlap_info in te_overlaps:
            te_parts = overlap_info["te_full_name"].split(':')
            superfamily = ':'.join(te_parts[2:]) if len(te_parts) >= 3 else \
                         te_parts[1] if len(te_parts) == 2 else "UnknownSuperfamily"
            superfamily_contributions[superfamily].append(overlap_info["overlap_coords"])

        for superfamily, intervals in superfamily_contributions.items():
            merged_intervals = merge_intervals(intervals)
            total_coverage = sum(end - start for start, end in merged_intervals)
            
            if total_coverage / tx_len >= overlap_fraction_tx_threshold:
                if enable_standalone_te_length_filter and standalone_te_length_ranges:
                    superfamily_name_only = superfamily.split(':')[-1]
                    
                    if superfamily_name_only in standalone_te_length_ranges:
                        range_str = standalone_te_length_ranges[superfamily_name_only]
                        try:
                            min_len, max_len = map(int, range_str.split('-'))
                            
                            if not (min_len <= tx_len <= max_len):
                                continue
                        except ValueError:
                            logging.warning(f"Malformed length range '{range_str}' for superfamily '{superfamily_name_only}', skipping length filter for this item")
                
                logging.debug(f"Transcript {tx_name} standalone: {total_coverage}bp "
                            f"({total_coverage/tx_len:.2%}) by {superfamily}")
                for overlap_data in te_overlaps:
                    te_parts = overlap_data["te_full_name"].split(':')
                    te_sf = ':'.join(te_parts[2:]) if len(te_parts) >= 3 else \
                           te_parts[1] if len(te_parts) == 2 else "UnknownSuperfamily"
                    if te_sf == superfamily:
                        standalone_te_set.add(overlap_data["te_full_name"])
                break

    for f in [mono_bed_s, te_bed_s]:
        os.path.exists(f) and os.remove(f)

    logging.info(f"Identified {len(standalone_te_set)} standalone TEs")
    return standalone_te_set

def fast_detect_chimeric_exonized(asm_gtf, ref_gtf, te_dict, te_global, out_dir,
                                  pc_supported_transcripts=None, multi_exon_tids=None):
    out_events = os.path.join(out_dir, "exonized_TE_events.tsv")
    with open(out_events, "w") as f:
        f.write("Transcript\tEventType\tChrom\tTxStart0\tTxEnd1\tTE_name\n")

    initiated_set, terminated_set, exonized_set, exonic_set = set(), set(), set(), set()

    if not asm_gtf or not os.path.exists(asm_gtf) or os.path.getsize(asm_gtf) == 0:
        logging.warning("Assembly GTF not found, skipping chimeric detection")
        return initiated_set, terminated_set, exonized_set, exonic_set

    logging.info("Starting TE classification with strict reference gene boundaries")

    ref_gene_bounds = build_ref_gene_boundaries(ref_gtf)

    tid_to_ref_gene = {}
    for record in gtf_parser.read_gtf(asm_gtf, features=['transcript']):
        tid = record.get('transcript_id')
        if not tid:
            continue
        attrs = record.get('attributes', {})
        ref_gene_name = attrs.get('cmp_ref_gene') or record.get('gene_name')
        if ref_gene_name and ref_gene_name != '-':
            tid_to_ref_gene[tid] = ref_gene_name

    ref_gene_name_to_bounds = {}
    for gid, gb in ref_gene_bounds.items():
        gname = gb.get('gene_name', gid)
        if gname not in ref_gene_name_to_bounds:
            ref_gene_name_to_bounds[gname] = gb
        else:
            existing = ref_gene_name_to_bounds[gname]
            if gb['chrom'] == existing['chrom']:
                ref_gene_name_to_bounds[gname] = {
                    'chrom': gb['chrom'],
                    'start': min(existing['start'], gb['start']),
                    'end': max(existing['end'], gb['end']),
                    'strand': gb['strand'],
                    'gene_name': gname
                }

    exons_by_tid = defaultdict(list)
    transcript_bounds_by_tid = {}
    asm_bed = os.path.join(out_dir, "assembled_transcripts.bed")
    pc_multi_exon_count = 0
    exons_written = 0
    with open(asm_bed, "w") as fo:
        for record in gtf_parser.read_gtf(asm_gtf, features=['exon']):
            if (tid := record.get('transcript_id')) and tid in (pc_supported_transcripts & multi_exon_tids):
                fo.write(f"{record['seqname']}\t{record['start']-1}\t{record['end']}\t"
                        f"{tid}\t0\t{record['strand']}\n")
                exons_written += 1
                exons_by_tid[tid].append((record['start'], record['end']))
                if tid not in transcript_bounds_by_tid:
                    transcript_bounds_by_tid[tid] = {
                        'chrom': record['seqname'],
                        'strand': record['strand'],
                        'start': record['start'],
                        'end': record['end']
                    }
                else:
                    transcript_bounds_by_tid[tid]['start'] = min(transcript_bounds_by_tid[tid]['start'], record['start'])
                    transcript_bounds_by_tid[tid]['end'] = max(transcript_bounds_by_tid[tid]['end'], record['end'])

    if pc_supported_transcripts and multi_exon_tids:
        pc_multi_exon_count = len(pc_supported_transcripts & multi_exon_tids)

    logging.info(f"Wrote {exons_written} exons from {pc_multi_exon_count} PC-supported multi-exonic transcripts to {asm_bed}")

    te_bed = os.path.join(out_dir, "finalTEs_forClassification.bed")
    with open(te_bed, "w") as fo:
        for fullte, c in te_dict.items():
            if c > 0 and (short_id := fullte.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short_id]
                fo.write(f"{ch}\t{st-1}\t{en}\t{fullte}\t0\t{strand}\n")

    asm_bed_s, te_bed_s = asm_bed + ".sorted", te_bed + ".sorted"
    safe_run_bedtools_sort(asm_bed, asm_bed_s)
    safe_run_bedtools_sort(te_bed, te_bed_s)

    intersect_out = os.path.join(out_dir, "tmp_TE_transcript_intersect.out")
    try:
        with open(intersect_out, "w") as f:
            subprocess.check_call(["bedtools", "intersect", "-wo",
                                 "-a", asm_bed_s, "-b", te_bed_s], stdout=f)
    except subprocess.CalledProcessError as e:
        logging.error(f"bedtools intersect failed: {e}")
        return initiated_set, terminated_set, exonized_set, exonic_set
    finally:
        for f in [asm_bed, te_bed, asm_bed_s, te_bed_s]:
            os.path.exists(f) and os.remove(f)

    hits_by_tid = defaultdict(list)
    with open(intersect_out) as f:
        for line in f:
            sp = line.strip().split("\t")
            if len(sp) >= 13 and int(sp[-1]) >= MIN_OVERLAP_BP:
                hits_by_tid[sp[3]].append({
                    "name": sp[9],
                    "start": int(sp[7]) + 1,
                    "end": int(sp[8])
                })

    with open(out_events, "a") as evf:
        processed_count = 0
        for tid, hits in hits_by_tid.items():
            if not pc_supported_transcripts or tid not in pc_supported_transcripts:
                logging.debug(f"Skipping {tid}: not in PC-supported set")
                continue
            if not multi_exon_tids or tid not in multi_exon_tids:
                logging.debug(f"Skipping {tid}: not multi-exonic")
                continue

            ref_gene_name = tid_to_ref_gene.get(tid)
            ref_bounds = ref_gene_name_to_bounds.get(ref_gene_name) if ref_gene_name else None
            if not ref_bounds:
                logging.debug(f"Skipping {tid}: no reference gene boundary found")
                continue

            tx_bounds = transcript_bounds_by_tid.get(tid)
            if not tx_bounds:
                logging.debug(f"Skipping {tid}: no transcript boundary found")
                continue

            ref_start = ref_bounds['start']
            ref_end = ref_bounds['end']
            ref_strand = ref_bounds['strand']
            tx_start = tx_bounds['start']
            tx_end = tx_bounds['end']
            tx_strand = tx_bounds['strand']

            processed_count += 1
            tx_tss = tx_end if tx_strand == '-' else tx_start
            tx_tes = tx_start if tx_strand == '-' else tx_end
            ref_tss = ref_end if ref_strand == '-' else ref_start
            ref_tes = ref_start if ref_strand == '-' else ref_end

            local_initiated, local_terminated = set(), set()

            for hit in hits:
                te_name, te_start, te_end = hit["name"], hit["start"], hit["end"]

                if te_start <= tx_tss <= te_end:
                    initiated_set.add(te_name)
                    local_initiated.add(te_name)
                    evf.write(f"{tid}\tTE_initiated_ref_pc_supported\t{tx_bounds['chrom']}\t"
                            f"{tx_start-1}\t{tx_end}\t{te_name}\n")

                if te_start > ref_end or te_end < ref_start:
                    continue

                if ref_start <= tx_tes <= ref_end and te_start <= tx_tes <= te_end and te_name not in local_initiated:
                    terminated_set.add(te_name)
                    local_terminated.add(te_name)
                    evf.write(f"{tid}\tTE_terminated_ref_pc_supported\t{tx_bounds['chrom']}\t"
                            f"{tx_start-1}\t{tx_end}\t{te_name}\n")

            exonized_candidates = set()
            for h in hits:
                if h['start'] <= ref_end and h['end'] >= ref_start:
                    exonized_candidates.add(h['name'])
            exonized_candidates -= local_initiated
            exonized_candidates -= local_terminated

            if exonized_candidates:
                splice_junctions = set()
                for ex_start, ex_end in exons_by_tid.get(tid, []):
                    if ref_start <= ex_start <= ref_end:
                        if ex_start != ref_tss and ex_start != ref_tes:
                            splice_junctions.add(ex_start)
                    if ref_start <= ex_end <= ref_end:
                        if ex_end != ref_tss and ex_end != ref_tes:
                            splice_junctions.add(ex_end)
                te_coords = {h['name']: (h['start'], h['end']) for h in hits}
                for te_name in exonized_candidates:
                    te_s, te_e = te_coords[te_name]
                    if any(te_s <= sj <= te_e for sj in splice_junctions):
                        exonized_set.add(te_name)
                        evf.write(f"{tid}\tTE_exonized_ref_pc_supported\t{ref_bounds['chrom']}\t"
                                f"{ref_start-1}\t{ref_end}\t{te_name}\n")
                    else:
                        exonic_set.add(te_name)
                        evf.write(f"{tid}\tTE_exonic_ref_pc_supported\t{ref_bounds['chrom']}\t"
                                f"{ref_start-1}\t{ref_end}\t{te_name}\n")

    logging.info(f"Processed {processed_count} transcripts for chimeric TE detection")
    logging.info(f"Found {len(initiated_set)} TE-initiated, {len(terminated_set)} TE-terminated, "
                 f"{len(exonized_set)} TE-exonized, {len(exonic_set)} TE-exonic")

    os.path.exists(intersect_out) and os.remove(intersect_out)

    logging.info("TE classification finished")
    return initiated_set, terminated_set, exonized_set, exonic_set

def write_filtering_stats(filtered_dir, all_samples):
    step_descriptions = {
        "step0_removeUnknownSat": "Remove Unknown/Satellite TEs",
        "step1_removeRrna": "Remove rRNA overlap",
        "step2_keepAssemblyExons": "Keep assembly TEs",
        "step3_removeReadthrough": "Remove Readthrough TEs",
        "step4_removeRef3utr": "Remove 3'UTR overlap",
        "step5_removeRef5utr": "Remove 5'UTR overlap",
        "step6_removeStandaloneTEs": "Remove Standalone TEs",
        "step7_removeLncExons": "Remove lncRNA overlap",
        "step8_removeChimericInitiation": "TE-initiated",
        "step9_removeChimericTermination": "TE-terminated",
        "step10_removeChimericExonized": "TE-exonized",
        "step11_removeExonic": "TE-exonic",
        "step_intron_retention": "Remove Intron Retention TEs",
        "step12_removePseudogeneExons": "Remove pseudogene exon overlap"
    }
    
    steps = sorted({st for sm in _step_stats for st in _step_stats[sm]})
    
    with open(os.path.join(filtered_dir, "filtering_stats_steps.tsv"), "w") as fo:
        header = ["Sample"] + [f"{step_descriptions.get(s, s)}_{suffix}" 
                              for s in steps for suffix in ["Before", "Removed", "After"]]
        fo.write("\t".join(header) + "\n")
        
        for sm in sorted(_step_stats.keys()):
            row = [sm]
            for st in steps:
                bfr, rem, afr = _step_stats[sm].get(st, (0, 0, 0))
                row.extend([str(bfr), str(rem), str(afr)])
            fo.write("\t".join(row) + "\n")

def _load_deseq2_results(config):
    """Load DESeq2 results from TEs_differential_expression directory."""
    deseq2_dir = os.path.join(config.get('output_dir', ''), "TEs_differential_expression")
    
    logging.info(f"Looking for DESeq2 results in: {deseq2_dir}")
    
    if not os.path.exists(deseq2_dir):
        logging.warning(f"DESeq2 directory not found: {deseq2_dir}. TE_summary will not include significance columns.")
        return {}
    
    pattern = os.path.join(deseq2_dir, "assembly_intersected_TEs_DESeq2_results.csv")
    
    if not os.path.exists(pattern):
        logging.warning(f"No DESeq2 results file found at: {pattern}. TE_summary will not include significance columns.")
        return {}
    
    results_file = pattern
    logging.info(f"Loading DESeq2 results from: {results_file}")
    
    try:
        import csv
        deseq2_data = {}
        with open(results_file, 'r') as f:
            reader = csv.DictReader(f)
            for row in reader:
                feature_id = row.get('feature_id', '')
                if not feature_id:
                    continue
                
                # which p-value column to use (svalue or padj)
                p_col = 'svalue' if 'svalue' in row else 'padj'
                p_value = row.get(p_col, 'NA')
                lfc = row.get('log2FoldChange', 'NA')
                
                # significance based on config thresholds
                try:
                    p_val_float = float(p_value) if p_value not in ['NA', '', 'nan', 'None'] else None
                    lfc_float = float(lfc) if lfc not in ['NA', '', 'nan', 'None'] else None
                    
                    # cutoffs from config
                    deseq_opts = config.get('deseq2_options', {})
                    if p_col == 'svalue':
                        p_cutoff = deseq_opts.get('svalue_cutoff', 0.01)
                    else:
                        p_cutoff = deseq_opts.get('alpha', 0.05)
                    lfc_cutoff = deseq_opts.get('lfc_threshold', 1.0)
                    
                    is_significant = 'insignificant'
                    if p_val_float is not None and lfc_float is not None:
                        if p_val_float < p_cutoff and abs(lfc_float) >= lfc_cutoff:
                            is_significant = 'significant'
                    
                    deseq2_data[feature_id] = {
                        'significance': is_significant,
                        'padj': p_value,
                        'log2FoldChange': lfc
                    }
                except (ValueError, TypeError):
                    deseq2_data[feature_id] = {
                        'significance': 'NA',
                        'padj': p_value,
                        'log2FoldChange': lfc
                    }
        
        logging.info(f"Loaded DESeq2 results for {len(deseq2_data)} TEs from {results_file}")
        return deseq2_data
    except Exception as e:
        logging.error(f"Failed to load DESeq2 results from {results_file}: {e}")
        import traceback
        logging.error(traceback.format_exc())
        return {}

def create_te_summary(filtered_dir, all_samples, te_global, ref_gtf, merged_gtf, config,
                     pc_supported_transcripts=None, multi_exon_tids=None,
                     all_supported_transcripts=None):
    te_matrices_dir = os.path.join(filtered_dir, "TE_matrices")
    search_dir = te_matrices_dir if os.path.exists(te_matrices_dir) else filtered_dir
    
    discovered_TEs = set()
    logging.info("Collecting all TEs from every classification step file...")
    for sm in all_samples:
        for filename in os.listdir(search_dir):
            if filename.startswith(f"{sm}.") and filename.endswith(".cntTable"):
                path = os.path.join(search_dir, filename)
                if os.path.exists(path):
                    _, ted = read_cnt_table(path)
                    discovered_TEs.update(ted.keys())
    logging.info(f"Discovered {len(discovered_TEs)} total TEs across all classification steps")

    excluded_keywords = _get_non_te_keyword_set(config)
    before_exclusion_count = len(discovered_TEs)
    discovered_TEs = {te for te in discovered_TEs if not _is_non_te_locus(te, excluded_keywords)}
    logging.info(
        f"Excluded {before_exclusion_count - len(discovered_TEs)} non-TE loci from TE summary using configured keyword set"
    )
    
    step_order = [
        ("step0_removeUnknownSat", "classify_unknown_satellite_tes"),
        ("step1_removeRrna", "classify_by_rrna"),
        ("step2_keepAssemblyExons", "classify_by_assembly_novel_exons"),
        ("step3_removeReadthrough", "classify_readthrough"),
        ("step4_removeRef3utr", "classify_by_ref_3utr"),
        ("step5_removeRef5utr", "classify_by_ref_5utr"),
        ("step6_removeStandaloneTEs", "classify_standalone_tes"),
        ("step7_removeLncExons", "classify_by_ref_lnc_exons"),
        ("step8_removeChimericInitiation", "classify_chimeric_initiation"),
        ("step9_removeChimericTermination", "classify_chimeric_termination"),
        ("step10_removeChimericExonized", "classify_chimeric_exonized"),
        ("step11_removeExonic", "classify_chimeric_exonic"),
        ("step_intron_retention", "classify_intron_retention"),
        ("step12_removePseudogeneExons", "classify_by_ref_pseudogene_exons")
    ]
    
    classification_map = {}
    for step_name, label in step_order:
        for sm in all_samples:
            if step_name == "step2_keepAssemblyExons":
                continue
            path = os.path.join(search_dir, f"{sm}.{step_name}_classified.cntTable")
            if os.path.exists(path):
                _, removed_te_dict = read_cnt_table(path)
                for te in removed_te_dict:
                    if te not in classification_map:
                        classification_map[te] = label
    
    final_class = {te: classification_map.get(te, "unclassified") for te in discovered_TEs}
    
    te_bed = os.path.join(filtered_dir, "tmp_discovered_TEs.bed")
    with open(te_bed, "w") as fo:
        for te in discovered_TEs:
            if (short := te.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short]
                fo.write(f"{ch}\t{st-1}\t{en}\t{te}\t0\t{strand}\n")
    
    sorted_te_bed = te_bed + ".sorted"
    safe_run_bedtools_sort(te_bed, sorted_te_bed)
    os.remove(te_bed)

    asm_tx_to_ref_gene = {}
    if merged_gtf and os.path.exists(merged_gtf):
        logging.info(f"Reading transcript-to-gene mapping from: {merged_gtf}")
        with open(merged_gtf) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) >= 9 and parts[2].lower() == 'transcript':
                    attrs = gtf_parser.GTFParser.parse_attributes(parts[8])
                    tid = attrs.get('transcript_id') or attrs.get('oId')
                    gene_name = attrs.get('cmp_ref_gene') or attrs.get('gene_name') or attrs.get('cmp_ref')
                    if tid and gene_name and gene_name != '-':
                        asm_tx_to_ref_gene[tid] = gene_name
    else:
        logging.warning(f"Gffcompare-annotated GTF not found or invalid: {merged_gtf}")
    
    asm_bed = os.path.join(filtered_dir, "tmp_merged_transcripts.bed")
    if merged_gtf and os.path.exists(merged_gtf):
        logging.info("Creating summary using ALL transcripts from merged GTF (no biotype/exon-count filter)")
        gtf_parser.gtf_to_bed(merged_gtf, ['exon'], asm_bed, 'transcript_id',
                             None, True)
    else:
        open(asm_bed, "w").close()
    
    asm_bed_s = asm_bed + ".sorted"
    safe_run_bedtools_sort(asm_bed, asm_bed_s)
    os.remove(asm_bed)
    
    def collect_overlaps(te_bed, tx_bed):
        out_map = defaultdict(set)
        if not all(os.path.exists(p) and os.path.getsize(p) > 0 for p in [te_bed, tx_bed]):
            return out_map
        
        proc = subprocess.run(["bedtools", "intersect", "-wo", "-a", te_bed, "-b", tx_bed],
                            capture_output=True, text=True, check=False)
        
        for line in proc.stdout.strip().split("\n"):
            if not line:
                continue
            sp = line.split("\t")
            if len(sp) >= 13:
                try:
                    if int(sp[-1]) >= MIN_OVERLAP_BP:
                        out_map[sp[3]].add(sp[9])
                except (ValueError, IndexError):
                    continue
        return out_map
    
    asm_map = collect_overlaps(sorted_te_bed, asm_bed_s)
    
    te_to_ref_genes = defaultdict(set)
    for te_name, tx_ids in asm_map.items():
        for tx_id in tx_ids:
            if ref_gene := asm_tx_to_ref_gene.get(tx_id):
                te_to_ref_genes[te_name].add(ref_gene)
    
    for f in [asm_bed_s, sorted_te_bed]:
        os.path.exists(f) and os.remove(f)
    
    with open(os.path.join(filtered_dir, "TE_summary.tsv"), "w") as fo:
        fo.write("TE_name\tChrom\tStart\tEnd\tStrand\tAssemblyTranscripts\t"
                "RefGenes\tClassification\tSignificance\tPadj\tLog2FoldChange\n")
        for te in sorted(discovered_TEs):
            if (short := te.split(":")[0]) in te_global:
                ch, st, en, strand = te_global[short]
                asm_list = ','.join(sorted(asm_map.get(te, [])))
                ref_list = ','.join(sorted(te_to_ref_genes.get(te, [])))
                fo.write(f"{te}\t{ch}\t{st}\t{en}\t{strand}\t{asm_list}\t{ref_list}\t"
                        f"{final_class[te]}\tNA\tNA\tNA\n")
    
    logging.info("TE summary created (DESeq2 results will be added after differential expression analysis)")


def _create_pseudogene_exons_bed(reference_gtf, output_bed_path, pseudogene_types):
    logging.info("Creating pseudogene exon BED from reference GTF...")
    if not reference_gtf or not os.path.exists(reference_gtf):
        logging.warning("Reference GTF not found; pseudogene BED will be empty.")
        open(output_bed_path, "w").close()
        return

    pseudo_type_lower = {p.lower() for p in pseudogene_types}
    pseudo_gene_ids = set()
    pseudo_gene_names = set()

    for rec in gtf_parser.read_gtf(reference_gtf, features=['gene']):
        if (gtype := (rec.get('gene_type') or rec.get('gene_biotype') or "").lower()) in pseudo_type_lower:
            if gid := rec.get('gene_id'):
                pseudo_gene_ids.add(gid.split('.', 1)[0])
            if gname := rec.get('gene_name'):
                pseudo_gene_names.add(gname)

    if not pseudo_gene_ids and not pseudo_gene_names:
        logging.info("No pseudogene genes detected with provided biotypes.")
        open(output_bed_path, "w").close()
        return

    written = 0
    with open(output_bed_path, "w") as out_bed:
        for rec in gtf_parser.read_gtf(reference_gtf, features=['exon']):
            gid_core = rec.get('gene_id', '').split('.', 1)[0] if rec.get('gene_id') else None
            gname = rec.get('gene_name')
            if (gid_core and gid_core in pseudo_gene_ids) or (gname and gname in pseudo_gene_names):
                out_bed.write(f"{rec['seqname']}\t{rec['start']-1}\t{rec['end']}\t{rec.get('transcript_id','pseudo_exon')}\t0\t{rec['strand']}\n")
                written += 1

    if written == 0:
        logging.info("Pseudogene exon BED is empty after filtering.")
    else:
        sorted_tmp = output_bed_path + ".sorted"
        safe_run_bedtools_sort(output_bed_path, sorted_tmp)
        shutil.move(sorted_tmp, output_bed_path)
        logging.info(f"Wrote {written} pseudogene exons to {output_bed_path}")

class TEClassifier:
    
    def __init__(self, config, samples_data, merged_assembly_gtf, main_output_dir):
        self.config = config
        self.samples_data = samples_data
        self.merged_assembly_gtf = merged_assembly_gtf
        self.main_output_dir = main_output_dir
        
        self.classification_opts = config.get('te_classification_options', {})
        self.non_te_keywords = _get_non_te_keyword_set(config)
        self.deseq2_opts = config.get('deseq2_options', {})
        
        self.output_dir = os.path.join(main_output_dir, 
                                      self.classification_opts.get('classification_output_dir_name', 
                                                                   "classification_results"))
        os.makedirs(self.output_dir, exist_ok=True)
        
        self.samples = [s['sample_id'] for s in samples_data]
        self.control_samples = [s['sample_id'] for s in samples_data 
                               if s.get('group') == self.deseq2_opts.get('control_group', 'control')]
        self.treatment_samples = [s['sample_id'] for s in samples_data 
                                 if s.get('group') == self.deseq2_opts.get('treatment_group', 'treatment')]
        
        # number of threads for GTF parser from config
        self.num_workers = self.config.get('global_threads', None)
        if self.num_workers:
            os.environ['GTF_PARSER_WORKERS'] = str(self.num_workers)
            logging.info(f"Set GTF parser to use {self.num_workers} worker threads")
        
        self._setup_module_state()
        self._validate_inputs()
        
    def _setup_module_state(self):
        global MIN_OVERLAP_BP, _step_stats, _multi_exon_te_set, _te_to_gene_map
        MIN_OVERLAP_BP = self.classification_opts.get('min_overlap_bp', 30)
        _step_stats.clear()
        _multi_exon_te_set.clear()
        _te_to_gene_map.clear()
        
    def _validate_inputs(self):
        if not self.samples:
            raise utils.PipelineError("No samples provided for TE classification.")
            
        reference_gtf = self.config.get('genome_annotation_gtf')
        if not reference_gtf or not os.path.exists(reference_gtf):
            raise utils.PipelineError(f"Reference GTF file not found: {reference_gtf}")
            
        te_locations_file = self.config.get('te_locations_file_for_classification') or self.classification_opts.get('te_locations_file_for_classification')
        if not te_locations_file or not os.path.exists(te_locations_file):
            raise utils.PipelineError(f"TE locations file not found: {te_locations_file}")
            
    def _load_sample_data(self):
        """Load TE count data for all samples."""
        sample_data = {}
        for s_info in self.samples_data:
            sample_id = s_info['sample_id']
            te_counts_path = s_info.get('te_counts_path')
            
            if not te_counts_path or not os.path.exists(te_counts_path):
                logging.warning(f"TE count file not found for sample {sample_id}")
                sample_data[sample_id] = {'gene_lines': [], 'te_dict': {}}
                continue
                
            gene_lines, te_dict = read_cnt_table(te_counts_path)
            sample_data[sample_id] = {'gene_lines': gene_lines, 'te_dict': te_dict}
            
        return sample_data
        
    def _prepare_annotation_files(self):
        """Prepare all annotation BED files, reusing existing ones if available."""
        reference_gtf = self.config.get('genome_annotation_gtf')
        
        annotations_dir = os.path.join(self.output_dir, "annotations")
        annot_prefix = os.path.join(self.output_dir, "annotation_features_for_classification")
        annot_prefix_in_subdir = os.path.join(annotations_dir, "annotation_features_for_classification")
        
        expected_files = {
            'pc_exons': f"{annot_prefix}.exons_pc.bed",
            'lnc_exons': os.path.join(self.output_dir, "assembly_derived_lncrna_exons.bed"),
            '3utr': f"{annot_prefix}.3utr.bed",
            '5utr': f"{annot_prefix}.5utr.bed",
            'rrna': os.path.join(self.output_dir, "rRNA_for_classification.bed"),
            'assembly_exons': os.path.join(self.output_dir, "assembly_exons_for_classification.bed"),
            'pseudogene_exons': os.path.join(self.output_dir, "reference_pseudogene_exons.bed")
        }
        
        all_exist_in_subdir = os.path.exists(annotations_dir)
        if all_exist_in_subdir:
            for key, path in expected_files.items():
                basename = os.path.basename(path)
                subdir_path = os.path.join(annotations_dir, basename)
                if not os.path.exists(subdir_path):
                    all_exist_in_subdir = False
                    break
        
        if all_exist_in_subdir:
            logging.info(f"Reusing existing annotation files from {annotations_dir}")
            for key, path in expected_files.items():
                basename = os.path.basename(path)
                src = os.path.join(annotations_dir, basename)
                if not os.path.exists(path):
                    try:
                        shutil.copy2(src, path)
                        logging.debug(f"Copied {basename} from annotations/ for processing")
                    except OSError as e:
                        logging.warning(f"Could not copy {basename}: {e}")
        else:
            logging.info("Generating new annotation BED files")
            generate_annotation_beds(reference_gtf, annot_prefix, self.merged_assembly_gtf)
            
            assembly_lncrna_bed_path = expected_files['lnc_exons']
            self._create_lncrna_bed_from_assembly(assembly_lncrna_bed_path)

            pseudo_bed_path = expected_files['pseudogene_exons']
            pseudo_types = self.classification_opts.get('pseudogene_gene_types_in_gtf', [])
            _create_pseudogene_exons_bed(reference_gtf, pseudo_bed_path, pseudo_types)

            expected_files['rrna'] = self._prepare_rrna_bed()
            expected_files['assembly_exons'] = self._prepare_assembly_exons_bed()
        
        return expected_files
                
    def _prepare_rrna_bed(self):
        """Prepare combined rRNA BED file."""
        reference_gtf = self.config.get('genome_annotation_gtf')
        custom_rrna_gtf = self.config.get('custom_rrna_gtf_for_classification') or self.classification_opts.get('custom_rrna_gtf_for_classification')
        custom_rrna_bed = self.config.get('custom_rrna_bed_for_classification') or self.classification_opts.get('custom_rrna_bed_for_classification')
        
        rrna_from_ref = os.path.join(self.output_dir, "rRNA_transcripts_from_ref_gtf.bed")
        final_rrna_bed = os.path.join(self.output_dir, "rRNA_for_classification.bed")
        
        build_rrna_bed(reference_gtf, custom_rrna_gtf, rrna_from_ref)
        
        if (custom_rrna_bed and os.path.exists(custom_rrna_bed) and 
            os.path.getsize(custom_rrna_bed) > 0):
            merge_two_beds(rrna_from_ref, custom_rrna_bed, final_rrna_bed)
        elif os.path.exists(rrna_from_ref) and os.path.getsize(rrna_from_ref) > 0:
            shutil.copy(rrna_from_ref, final_rrna_bed)
        else:
            logging.warning("No rRNA annotation found")
            open(final_rrna_bed, "w").close()
            
        return final_rrna_bed
        
    def _create_lncrna_bed_from_assembly(self, output_bed_path):
        """Create lncRNA BED file from de novo assembly."""
        logging.info("Creating lncRNA exon BED file from de novo assembly...")

        def strip_version(id_str):
            return id_str.split('.', 1)[0] if isinstance(id_str, str) else None

        reference_gtf = self.config.get('genome_annotation_gtf')
        lncrna_gene_types = [s.lower() for s in self.classification_opts.get('lncrna_gene_types_in_gtf', ['lncRNA'])]

        lncrna_ref_gene_ids = set()
        lncrna_ref_gene_names = set()
        ref_tx_to_gene_map = {}

        logging.info("Pass 1: Reading reference GTF to build lncRNA maps...")
        for record in gtf_parser.read_gtf(reference_gtf, features=['gene']):
            gene_type = record.get('gene_type', '')
            if any(g_type in gene_type for g_type in lncrna_gene_types):
                gene_id_no_version = strip_version(record.get('gene_id'))
                if gene_id_no_version:
                    lncrna_ref_gene_ids.add(gene_id_no_version)
                if record.get('gene_name'):
                    lncrna_ref_gene_names.add(record['gene_name'])

        for record in gtf_parser.read_gtf(reference_gtf, features=['transcript']):
            tx_id_no_version = strip_version(record.get('transcript_id'))
            gene_id_no_version = strip_version(record.get('gene_id'))
            if tx_id_no_version and gene_id_no_version:
                ref_tx_to_gene_map[tx_id_no_version] = gene_id_no_version

        if not lncrna_ref_gene_ids and not lncrna_ref_gene_names:
            logging.warning("No lncRNA genes found in reference GTF. Output BED will be empty.")
            open(output_bed_path, "w").close()
            return
        logging.info(f"Found {len(lncrna_ref_gene_ids)} lncRNA gene IDs and {len(lncrna_ref_gene_names)} lncRNA gene names in reference.")

        if not (self.merged_assembly_gtf and os.path.exists(self.merged_assembly_gtf)):
            logging.warning("Merged assembly GTF not found. Cannot create lncRNA BED from assembly.")
            open(output_bed_path, "w").close()
            return

        xloc_is_lncrna = {}
        allowed_class_codes = {'=', 'c', 'j', 'k'}
        logging.info("Pass 2: Reading assembly GTF to map assembly IDs to lncRNA status.")
        for record in gtf_parser.read_gtf(self.merged_assembly_gtf, features=['transcript']):
            assembly_gene_id = record.get('gene_id')
            if not assembly_gene_id or assembly_gene_id in xloc_is_lncrna:
                continue

            class_code = record.get('attributes', {}).get('class_code')
            if not class_code or class_code not in allowed_class_codes:
                continue

            is_lncrna = False
            
            ref_tx_id = strip_version(record['attributes'].get('cmp_ref'))
            if ref_tx_id:
                ref_gene_id = ref_tx_to_gene_map.get(ref_tx_id)
                if ref_gene_id and ref_gene_id in lncrna_ref_gene_ids:
                    is_lncrna = True
            
            if not is_lncrna:
                gene_name = record.get('gene_name')
                if gene_name and gene_name in lncrna_ref_gene_names:
                    is_lncrna = True
            
            if is_lncrna:
                xloc_is_lncrna[assembly_gene_id] = True

        logging.info(f"Identified {len(xloc_is_lncrna)} assembled gene loci corresponding to reference lncRNAs.")

        written_exons = 0
        logging.info("Pass 3: Writing exons from assembly that match lncRNA criteria.")
        with open(output_bed_path, "w") as f_out:
            for record in gtf_parser.read_gtf(self.merged_assembly_gtf, features=['exon']):
                assembly_gene_id = record.get('gene_id')
                if xloc_is_lncrna.get(assembly_gene_id):
                    bed_line = (f"{record['seqname']}\t{record['start'] - 1}\t{record['end']}\t"
                                f"{record.get('transcript_id', 'lncRNA_exon')}\t0\t{record['strand']}\n")
                    f_out.write(bed_line)
                    written_exons += 1
        
        logging.info(f"Wrote {written_exons} lncRNA exons from the assembly to {output_bed_path}")
        
        if written_exons > 0:
            sorted_bed_path = output_bed_path + ".sorted"
            safe_run_bedtools_sort(output_bed_path, sorted_bed_path)
            shutil.move(sorted_bed_path, output_bed_path)
                 
    def _prepare_assembly_exons_bed(self):
        """Prepare assembly exons BED file."""
        assembly_exons_bed = os.path.join(self.output_dir, "assembly_exons_for_classification.bed")
        
        if not (self.merged_assembly_gtf and os.path.exists(self.merged_assembly_gtf) and 
                os.path.getsize(self.merged_assembly_gtf) > 0):
            logging.warning("Merged assembly GTF not available")
            open(assembly_exons_bed, "w").close()
            return assembly_exons_bed
            
        exons_data = []
        with open(self.merged_assembly_gtf, "r") as fin:
            for ln_idx, ln in enumerate(fin):
                if ln.startswith("#"):
                    continue
                    
                parts = ln.split("\t")
                if len(parts) < 9 or parts[2].lower() != "exon":
                    continue
                    
                attributes = gtf_parser.GTFParser.parse_attributes(parts[8])
                name = gtf_parser.GTFParser.get_attribute(attributes, 'transcript_id')
                if name is None:
                    name = f"asm_exon_{ln_idx+1}"
                
                chrom, start, end, strand = parts[0], int(parts[3]), int(parts[4]), parts[6]
                exons_data.append((chrom, start - 1, end, name, "0", strand))
                
        temp_bed = assembly_exons_bed + ".unsorted"
        with open(temp_bed, "w") as fo:
            for ex_data in exons_data:
                fo.write("\t".join(map(str, ex_data)) + "\n")
                
        safe_run_bedtools_sort(temp_bed, assembly_exons_bed)
        
        if os.path.exists(temp_bed):
            os.remove(temp_bed)
            
        return assembly_exons_bed
        
    def _get_mono_exon_transcripts(self, gffcompare_annotated_gtf):
        """Get set of mono-exonic transcript IDs from gffcompare-annotated GTF."""
        if not (gffcompare_annotated_gtf and os.path.exists(gffcompare_annotated_gtf)):
            return set()
        
        mono_exon_transcripts = {tid for tid, count in gtf_parser.count_transcript_exons([gffcompare_annotated_gtf]).items() if count == 1}
        logging.info(f"Identified {len(mono_exon_transcripts)} mono-exonic transcripts")
        return mono_exon_transcripts
        
    def _identify_multi_exon_tes(self, te_global, gffcompare_annotated_gtf):
        global _multi_exon_te_set, _te_to_gene_map
        logging.info("Identifying TEs that overlap with multi-exonic assembled transcripts...")
        _multi_exon_te_set.clear()
        _te_to_gene_map.clear()

        if not gffcompare_annotated_gtf or not os.path.exists(gffcompare_annotated_gtf):
            logging.warning("Gffcompare annotated GTF not found. Cannot identify multi-exon TEs for UTR filtering.")
            return

        tid_to_gene = {}
        for record in gtf_parser.read_gtf(gffcompare_annotated_gtf, features=['transcript']):
            tid = record.get('transcript_id')
            if not tid:
                continue
            attrs = record.get('attributes', {})
            gene_name = attrs.get('cmp_ref_gene') or record.get('gene_name')
            if gene_name and gene_name != '-':
                tid_to_gene[tid] = gene_name

        multi_exon_tids = {tid for tid, count in gtf_parser.count_transcript_exons([gffcompare_annotated_gtf]).items() if count >= 2}
        logging.info(f"Found {len(multi_exon_tids)} multi-exonic transcripts in the assembly.")
        if not multi_exon_tids:
            return

        all_te_bed = os.path.join(self.output_dir, "tmp_all_tes_for_multiexon_check.bed")
        with open(all_te_bed, "w") as f_out:
            for te_short, (ch, st, en, strand) in te_global.items():
                f_out.write(f"{ch}\t{st-1}\t{en}\t{te_short}\t0\t{strand}\n")
        all_te_bed_s = all_te_bed + ".sorted"
        safe_run_bedtools_sort(all_te_bed, all_te_bed_s)

        multi_exon_asm_bed = os.path.join(self.output_dir, "tmp_multi_exonic_asm_exons.bed")
        with open(multi_exon_asm_bed, "w") as f_out:
            for record in gtf_parser.read_gtf(gffcompare_annotated_gtf, features=['exon']):
                tid = record.get('transcript_id')
                if tid in multi_exon_tids:
                    f_out.write(
                        f"{record['seqname']}\t{record['start'] - 1}\t{record['end']}\t"
                        f"{tid}\t0\t{record['strand']}\n"
                    )
        multi_exon_asm_bed_s = multi_exon_asm_bed + ".sorted"
        safe_run_bedtools_sort(multi_exon_asm_bed, multi_exon_asm_bed_s)

        if os.path.exists(multi_exon_asm_bed_s) and os.path.getsize(multi_exon_asm_bed_s) > 0:
            cmd = ["bedtools", "intersect", "-wo", "-a", all_te_bed_s, "-b", multi_exon_asm_bed_s]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode == 0:
                for line in proc.stdout.strip().split("\n"):
                    if not line: continue
                    parts = line.split("\t")
                    if len(parts) < 13: continue
                    try:
                        overlap_len = int(parts[-1])
                        if overlap_len >= MIN_OVERLAP_BP:
                            te_short_name = parts[3]
                            _multi_exon_te_set.add(te_short_name)
                            asm_tid = parts[9]
                            gene = tid_to_gene.get(asm_tid)
                            if gene:
                                _te_to_gene_map[te_short_name].add(gene)
                    except (ValueError, IndexError):
                        continue
        
        logging.info(f"Identified {len(_multi_exon_te_set)} TEs overlapping multi-exon transcripts.")
        logging.info(f"Built TE-to-gene map for {len(_te_to_gene_map)} TEs.")

        for f in [all_te_bed, all_te_bed_s, multi_exon_asm_bed, multi_exon_asm_bed_s]:
            os.path.exists(f) and os.remove(f)
                
    def _apply_step_filter(self, sample_data, te_global, step_name, step_config, bed_file, 
                          remove_if_hits=True, keep_if_hits=False):
        if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
            logging.warning(f"BED file for {step_name} not found or empty")
            return self._create_empty_step_output(sample_data, step_name)
            
        min_overlap = self.classification_opts.get(f"{step_config}_min_overlap_bp", MIN_OVERLAP_BP)
        
        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue
                
            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']
            
            tes_to_remove = bedtools_intersect_TEnames(
                te_dict=te_dict, bed_file=bed_file, te_global=te_global,
                step_name=step_name, sample=sample_id,
                remove_if_hits=remove_if_hits, keep_if_hits=keep_if_hits,
                min_overlap_bp=min_overlap
            )
            
            removed_dict = remove_tes(te_dict, tes_to_remove)
            
            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict
            
        return step_name

    def _apply_3utr_filter(self, sample_data, te_global, step_name, step_config, bed_file):
        if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
            logging.warning(f"BED file for {step_name} not found or empty")
            return self._create_empty_step_output(sample_data, step_name)

        min_overlap = self.classification_opts.get(f"{step_config}_min_overlap_bp", MIN_OVERLAP_BP)

        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue

            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']

            tes_to_remove = bedtools_intersect_utr_gene_aware(
                te_dict=te_dict, bed_file=bed_file, te_global=te_global,
                step_name=step_name, sample=sample_id,
                min_overlap_bp=min_overlap
            )

            removed_dict = remove_tes(te_dict, tes_to_remove)

            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict

        return step_name

    def _apply_5utr_filter(self, sample_data, te_global, step_name, step_config, bed_file, initiated_set):
        if not bed_file or not os.path.exists(bed_file) or os.path.getsize(bed_file) == 0:
            logging.warning(f"BED file for {step_name} not found or empty")
            return self._create_empty_step_output(sample_data, step_name)

        min_overlap = self.classification_opts.get(f"{step_config}_min_overlap_bp", MIN_OVERLAP_BP)

        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue

            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']

            tes_to_remove = bedtools_intersect_utr_gene_aware(
                te_dict=te_dict, bed_file=bed_file, te_global=te_global,
                step_name=step_name, sample=sample_id,
                min_overlap_bp=min_overlap
            )

            if initiated_set:
                initiated_in_5utr = tes_to_remove & initiated_set
                if initiated_in_5utr:
                    logging.info(f"[{sample_id}] Excluding {len(initiated_in_5utr)} TE-initiated TEs from 5'UTR removal")
                    tes_to_remove -= initiated_in_5utr

            removed_dict = remove_tes(te_dict, tes_to_remove)

            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict

        return step_name
        
    def _apply_standalone_te_filter(self, sample_data, te_global, step_name, mono_exon_transcripts, gffcompare_annotated_gtf):
        globally_active_tes = self._get_globally_active_tes(sample_data)
        
        standalone_overlap_tx = self.classification_opts.get('standalone_te_overlap_fraction_tx', 0.80)
        enable_standalone_te_length_filter = self.classification_opts.get('enable_standalone_te_length_filter', False)
        standalone_te_length_ranges_by_superfamily = self.classification_opts.get('standalone_te_length_ranges_by_superfamily', {})
        
        standalone_tes = identify_standalone_tes(
            merged_gtf_path=gffcompare_annotated_gtf,
            te_global_map=te_global,
            current_active_tes_dict=globally_active_tes,
            out_dir_filtered=self.output_dir,
            mono_exon_transcript_ids=mono_exon_transcripts,
            overlap_fraction_tx_threshold=standalone_overlap_tx,
            enable_standalone_te_length_filter=enable_standalone_te_length_filter,
            standalone_te_length_ranges=standalone_te_length_ranges_by_superfamily
        )
            
        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue
                
            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']
            
            removed_dict = remove_tes(te_dict, standalone_tes)
            
            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict
            
        return step_name
        
    def _apply_unknown_satellite_filter(self, sample_data, step_name):
        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue
                
            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']
            
            before_count = sum(1 for v in te_dict.values() if v > 0)
            
            to_remove = [te for te in te_dict if _is_non_te_locus(te, self.non_te_keywords)]
            
            removed_dict = remove_tes(te_dict, to_remove)
            removed_count = sum(1 for v in removed_dict.values() if v > 0)
            after_count = before_count - removed_count
            
            record_step_stats(sample_id, step_name, before_count, removed_count, after_count)
            
            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict
            
        return step_name

    def _apply_intron_retention_filter(self, sample_data, te_global, step_name, 
                                       pc_supported_transcripts, multi_exon_tids, gffcompare_annotated_gtf):
        """Filter TEs in retained introns of the TE's host protein-coding gene only."""
        logging.info("Identifying TEs in retained introns of host protein-coding genes...")

        reference_gtf = self.config.get('genome_annotation_gtf')
        introns_bed_path = os.path.join(self.output_dir, "reference_introns.bed")
        generate_intron_bed(reference_gtf, introns_bed_path)

        if not os.path.exists(introns_bed_path) or os.path.getsize(introns_bed_path) == 0:
            logging.warning("No introns found in the reference GTF. Skipping intron retention step.")
            return self._create_empty_step_output(sample_data, step_name)

        assembly_pc_multi_exons_bed = os.path.join(self.output_dir, "assembly_pc_multi_exons.bed")
        with open(assembly_pc_multi_exons_bed, "w") as f_out:
            for record in gtf_parser.read_gtf(gffcompare_annotated_gtf, features=['exon']):
                tid = record.get('transcript_id')
                if tid and tid in pc_supported_transcripts and tid in multi_exon_tids:
                    f_out.write(
                        f"{record['seqname']}\t{record['start'] - 1}\t{record['end']}\t"
                        f"{tid}\t0\t{record['strand']}\n"
                    )

        if not os.path.exists(assembly_pc_multi_exons_bed) or os.path.getsize(assembly_pc_multi_exons_bed) == 0:
            logging.warning("No protein-coding, multi-exonic exons found. Skipping intron retention step.")
            return self._create_empty_step_output(sample_data, step_name)

        retained_introns_bed = os.path.join(self.output_dir, "retained_introns.bed")
        cmd = [
            "bedtools", "intersect",
            "-a", introns_bed_path,
            "-b", assembly_pc_multi_exons_bed,
            "-f", "1.0",
            "-wa"
        ]
        
        try:
            with open(retained_introns_bed, "w") as f_out:
                subprocess.run(cmd, stdout=f_out, check=True)
        except (subprocess.CalledProcessError, FileNotFoundError) as e:
            logging.error(f"Failed to find retained introns: {e}")
            return self._create_empty_step_output(sample_data, step_name)

        if not os.path.exists(retained_introns_bed) or os.path.getsize(retained_introns_bed) == 0:
            logging.info("No retained introns found. Skipping intron retention step.")
            return self._create_empty_step_output(sample_data, step_name)

        min_overlap = self.classification_opts.get("classify_intron_retention_min_overlap_bp", MIN_OVERLAP_BP)

        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue

            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']
            before_ct = sum(1 for v in te_dict.values() if v > 0)

            # Write active TEs to temp BED (only multi-exon TEs)
            tmp_bed = os.path.join(self.output_dir, f"tmp_ir_tes.{sample_id}.bed")
            with open(tmp_bed, "w") as fo:
                for full_te, cval in te_dict.items():
                    short_te = full_te.split(":")[0]
                    if short_te in te_global and short_te in _multi_exon_te_set:
                        ch, st, en, strand = te_global[short_te]
                        fo.write(f"{ch}\t{st-1}\t{en}\t{full_te}\t0\t{strand}\n")

            sorted_tmp = tmp_bed + ".sorted"
            safe_run_bedtools_sort(tmp_bed, sorted_tmp)
            os.remove(tmp_bed)

            if not os.path.exists(sorted_tmp) or os.path.getsize(sorted_tmp) == 0:
                record_step_stats(sample_id, step_name, before_ct, 0, before_ct)
                continue

            proc = subprocess.run(
                ["bedtools", "intersect", "-wo", "-a", sorted_tmp, "-b", retained_introns_bed],
                capture_output=True, text=True)
            os.remove(sorted_tmp)

            hits = set()
            if proc.returncode == 0 and proc.stdout:
                for ln in proc.stdout.strip().split("\n"):
                    if not ln:
                        continue
                    sp = ln.split("\t")
                    if len(sp) < 13:
                        continue
                    try:
                        overlap_len = int(sp[-1])
                    except ValueError:
                        continue
                    if overlap_len < min_overlap:
                        continue

                    te_name = sp[3]
                    te_short = te_name.split(":")[0]

                    # Extract gene_name from intron BED name field (gene_name|tid_intron_N)
                    intron_name_field = sp[9]
                    intron_gene = intron_name_field.split("|")[0] if "|" in intron_name_field else None

                    if intron_gene:
                        te_genes = _te_to_gene_map.get(te_short)
                        if not te_genes or intron_gene not in te_genes:
                            continue

                    hits.add(te_name)

            removed_ct_pos = sum(1 for x in hits if te_dict.get(x, 0) > 0)
            after_ct = before_ct - removed_ct_pos
            record_step_stats(sample_id, step_name, before_ct, removed_ct_pos, after_ct)

            removed_dict = remove_tes(te_dict, hits)
            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict

        return step_name
        
    def _apply_readthrough_filter(self, sample_data, te_global, step_name, reference_gtf,
                                   gffcompare_annotated_gtf, pc_supported_transcripts, multi_exon_tids):
        logging.info("Applying readthrough filter")
        globally_active_tes = self._get_globally_active_tes(sample_data)
        readthrough_set = detect_readthrough_transcripts(
            reference_gtf, gffcompare_annotated_gtf, globally_active_tes, te_global,
            self.output_dir, pc_supported_transcripts, multi_exon_tids)
        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue
            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']
            before_count = sum(1 for v in te_dict.values() if v > 0)
            removed_dict = remove_tes(te_dict, readthrough_set)
            removed_count = sum(1 for v in removed_dict.values() if v > 0)
            after_count = before_count - removed_count
            record_step_stats(sample_id, step_name, before_count, removed_count, after_count)
            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict
        return step_name

    def _apply_chimeric_step_filter(self, sample_data, step_name, te_set):
        logging.info(f"Applying chimeric filter: {step_name}")
        for sample_id in self.samples:
            if sample_id not in sample_data or not sample_data[sample_id].get('te_dict'):
                self._record_empty_sample_stats(sample_id, step_name)
                continue

            current_data = sample_data[sample_id]
            te_dict = current_data['te_dict']
            gene_lines = current_data['gene_lines']

            removed_dict = remove_tes(te_dict, te_set)

            self._write_step_outputs(sample_id, step_name, gene_lines, removed_dict, te_dict)
            current_data['te_dict'] = te_dict
        return step_name
        
    def _get_globally_active_tes(self, sample_data):
        """Get union of all active TEs across samples."""
        globally_active = {}
        for sample_id in self.samples:
            if te_dict := sample_data.get(sample_id, {}).get('te_dict'):
                for te_name, count in te_dict.items():
                    if count > 0:
                        globally_active[te_name] = max(globally_active.get(te_name, 0), count)
        return globally_active
        
    def _record_empty_sample_stats(self, sample_id, step_name):
        """Record empty statistics for a sample."""
        record_step_stats(sample_id, step_name, 0, 0, 0)
        empty_gene_lines = []
        if step_name == "step2_keepAssemblyExons":
            step2_path = os.path.join(self.output_dir, f"{sample_id}.{step_name}.cntTable")
            write_cnt_table(step2_path, empty_gene_lines, {})
        else:
            classified_path = os.path.join(self.output_dir, f"{sample_id}.{step_name}_classified.cntTable")
            write_cnt_table(classified_path, empty_gene_lines, {})
        
    def _write_step_outputs(self, sample_id, step_name, gene_lines, removed_dict, remaining_dict):
        """Write only classified (removed) count tables for each step, except step2."""
        if step_name == "step2_keepAssemblyExons":
            step2_path = os.path.join(self.output_dir, f"{sample_id}.{step_name}.cntTable")
            write_cnt_table(step2_path, gene_lines, remaining_dict)
        else:
            classified_path = os.path.join(self.output_dir, f"{sample_id}.{step_name}_classified.cntTable")
            write_cnt_table(classified_path, gene_lines, removed_dict)
        
    def _create_empty_step_output(self, sample_data, step_name):
        """Create empty output for a step (no filtering applied)."""
        for sample_id in self.samples:
            if sample_id in sample_data and sample_data[sample_id].get('te_dict'):
                before_count = sum(1 for v in sample_data[sample_id]['te_dict'].values() if v > 0)
                record_step_stats(sample_id, step_name, before_count, 0, before_count)
                
                current_data = sample_data[sample_id]
                gene_lines = current_data['gene_lines']
                te_dict = current_data['te_dict']
                
                self._write_step_outputs(sample_id, step_name, gene_lines, {}, te_dict)
            else:
                self._record_empty_sample_stats(sample_id, step_name)
                
        return step_name
        
    def _finalize_outputs(self, sample_data, last_step):
        """Finalize and write final classification outputs."""
        final_paths = []
    
        for s_info in self.samples_data:
            sample_id = s_info['sample_id']
            final_te_dict = sample_data.get(sample_id, {}).get('te_dict', {})
        
            final_path = os.path.join(self.output_dir, 
                                     f"{sample_id}.all_steps_classified_remaining.cntTable")
            write_cnt_table(final_path, [], final_te_dict)
            s_info['final_classified_te_counts_path'] = final_path
            final_paths.append({
                'sample_id': sample_id,
                'type': 'per_sample_all_steps_classified_remaining',
                'path': final_path
            })
        
        # Organize output files into subdirectories
        self._organize_output_files()
        return final_paths
        
    def _organize_output_files(self):
        """Organize .cntTable and .bed files into subdirectories."""
        te_matrices_dir = os.path.join(self.output_dir, "TE_matrices")
        annotations_dir = os.path.join(self.output_dir, "annotations")
        
        os.makedirs(te_matrices_dir, exist_ok=True)
        os.makedirs(annotations_dir, exist_ok=True)
        
        logging.info(f"Organizing output files in {self.output_dir}")
        
        # Mmove all .cntTable files to TE_matrices subdirectory
        for filename in os.listdir(self.output_dir):
            if filename.endswith('.cntTable'):
                src = os.path.join(self.output_dir, filename)
                dst = os.path.join(te_matrices_dir, filename)
                if os.path.isfile(src):
                    try:
                        shutil.move(src, dst)
                        logging.debug(f"Moved {filename} to TE_matrices/")
                    except OSError as e:
                        logging.warning(f"Could not move {filename}: {e}")
        
        # .bed files to annotations subdirectory
        for filename in os.listdir(self.output_dir):
            if filename.endswith('.bed'):
                src = os.path.join(self.output_dir, filename)
                dst = os.path.join(annotations_dir, filename)
                if os.path.isfile(src):
                    try:
                        shutil.move(src, dst)
                        logging.debug(f"Moved {filename} to annotations/")
                    except OSError as e:
                        logging.warning(f"Could not move {filename}: {e}")
        
        logging.info(f"Organized files: {len(os.listdir(te_matrices_dir))} .cntTable files, {len(os.listdir(annotations_dir))} .bed files")
                    
    def _get_gffcompare_annotated_gtf(self):
        if self.merged_assembly_gtf and os.path.exists(self.merged_assembly_gtf):
            if 'gffcompare' in self.merged_assembly_gtf.lower() or self.merged_assembly_gtf.endswith('.annotated.gtf'):
                logging.info(f"Using gffcompare-annotated GTF from transcriptome assembly: {self.merged_assembly_gtf}")
                return self.merged_assembly_gtf
            else:
                logging.warning(f"merged_assembly_gtf does not appear to be gffcompare-annotated: {self.merged_assembly_gtf}")
                logging.warning("This may cause incorrect TE classification. Attempting to find annotated GTF...")
                
                assembly_dir = os.path.join(self.main_output_dir, "transcriptome_assembly", "assembly_merged")
                annotated_gtf = os.path.join(assembly_dir, "gffcompare_on_stringtie_merge.annotated.gtf")
                
                if os.path.exists(annotated_gtf):
                    logging.info(f"Found annotated GTF at expected location: {annotated_gtf}")
                    return annotated_gtf
                else:
                    raise utils.PipelineError(
                        f"Cannot find gffcompare-annotated GTF. Expected at: {annotated_gtf}\n"
                        "The transcriptome assembly step should create this file with class_code attributes."
                    )
        else:
            raise utils.PipelineError(
                f"merged_assembly_gtf not found or invalid: {self.merged_assembly_gtf}"
            )
    
    def run(self):
        """Execute the TE classification pipeline."""
        logging.info("Starting TE Classification...")

        te_global = load_te_locations(
            self.config.get('te_locations_file_for_classification') or 
            self.classification_opts.get('te_locations_file_for_classification'))

        reference_gtf = self.config.get('genome_annotation_gtf')
        gffcompare_annotated_gtf = self._get_gffcompare_annotated_gtf()
        
        sample_data = self._load_sample_data()
        annotation_files = self._prepare_annotation_files()
        
        mono_exon_transcripts = self._get_mono_exon_transcripts(gffcompare_annotated_gtf)
        self._identify_multi_exon_tes(te_global, gffcompare_annotated_gtf)

        globally_active_tes = self._get_globally_active_tes(sample_data)
        initiated_set, terminated_set, exonized_set, exonic_set = set(), set(), set(), set()
        
        ref_gene_map = build_ref_gene_map(reference_gtf)
        pc_supported_transcripts, _, all_supported_transcripts = get_transcript_support(gffcompare_annotated_gtf, ref_gene_map)
        
        multi_exon_tids = {tid for tid, count in gtf_parser.count_transcript_exons([gffcompare_annotated_gtf]).items() if count >= 2}
        
        logging.info(f"Found {len(pc_supported_transcripts)} protein-coding supported transcripts")
        logging.info(f"Found {len(multi_exon_tids)} multi-exonic transcripts")
        
        if not pc_supported_transcripts:
            logging.warning("No protein-coding supported transcripts found. Chimeric TE detection will skip all transcripts.")
        if not multi_exon_tids:
            logging.warning("No multi-exonic transcripts found. Chimeric TE detection will skip all transcripts.")

        if globally_active_tes and gffcompare_annotated_gtf and os.path.exists(gffcompare_annotated_gtf) and os.path.getsize(gffcompare_annotated_gtf) > 0:
            # Use gffcompare_annotated_gtf (NOT merged_assembly_gtf) to ensure consistency
            initiated_set, terminated_set, exonized_set, exonic_set = fast_detect_chimeric_exonized(
                gffcompare_annotated_gtf, reference_gtf, globally_active_tes, te_global,
                self.output_dir, pc_supported_transcripts, multi_exon_tids)
        else:
            logging.warning("Cannot perform chimeric TE detection")

        # Step mapping
        step_mapping = {
            "classify_unknown_satellite_tes": "step0_removeUnknownSat",
            "classify_by_rrna": "step1_removeRrna",
            "classify_by_assembly_novel_exons": "step2_keepAssemblyExons",
            "classify_readthrough": "step3_removeReadthrough",
            "classify_by_ref_3utr": "step4_removeRef3utr",
            "classify_by_ref_5utr": "step5_removeRef5utr",
            "classify_standalone_tes": "step6_removeStandaloneTEs",
            "classify_by_ref_lnc_exons": "step7_removeLncExons",
            "classify_by_ref_pseudogene_exons": "step12_removePseudogeneExons",
            "classify_intron_retention": "step_intron_retention",
            "classify_chimeric_initiation": "step8_removeChimericInitiation",
            "classify_chimeric_termination": "step9_removeChimericTermination",
            "classify_chimeric_exonized": "step10_removeChimericExonized",
            "classify_chimeric_exonic": "step11_removeExonic",
        }

        last_step = None
        step_order = self.classification_opts.get("classification_step_order", [])

        for step_config in step_order:
            step_name = step_mapping.get(step_config, step_config)
            logging.info(f"Processing step: {step_config} (as {step_name})")

            if step_config == "classify_unknown_satellite_tes":
                last_step = self._apply_unknown_satellite_filter(sample_data, step_name)
            elif step_config == "classify_by_assembly_novel_exons":
                last_step = self._apply_step_filter(sample_data, te_global, step_name, step_config,
                                                  annotation_files['assembly_exons'],
                                                  remove_if_hits=False, keep_if_hits=True)
            elif step_config == "classify_readthrough":
                last_step = self._apply_readthrough_filter(
                    sample_data, te_global, step_name, reference_gtf,
                    gffcompare_annotated_gtf, pc_supported_transcripts, multi_exon_tids)
            elif step_config == "classify_by_ref_3utr":
                last_step = self._apply_3utr_filter(sample_data, te_global, step_name, step_config,
                                                   annotation_files['3utr'])
            elif step_config == "classify_by_ref_5utr":
                last_step = self._apply_5utr_filter(sample_data, te_global, step_name, step_config,
                                                   annotation_files['5utr'], initiated_set)
            elif step_config == "classify_standalone_tes":
                last_step = self._apply_standalone_te_filter(sample_data, te_global, step_name,
                                                           mono_exon_transcripts, gffcompare_annotated_gtf)
            elif step_config == "classify_by_ref_lnc_exons":
                last_step = self._apply_step_filter(sample_data, te_global, step_name, step_config,
                                                    annotation_files['lnc_exons'])
            elif step_config == "classify_by_ref_pseudogene_exons":
                last_step = self._apply_step_filter(sample_data, te_global, step_name, step_config,
                                                    annotation_files['pseudogene_exons'])
            elif step_config == "classify_by_rrna":
                last_step = self._apply_step_filter(sample_data, te_global, step_name, step_config,
                                                  annotation_files['rrna'])
            elif step_config == "classify_intron_retention":
                last_step = self._apply_intron_retention_filter(sample_data, te_global, step_name, 
                                                               pc_supported_transcripts, multi_exon_tids, gffcompare_annotated_gtf)
            elif step_config == "classify_chimeric_initiation":
                last_step = self._apply_chimeric_step_filter(sample_data, step_name, initiated_set)
            elif step_config == "classify_chimeric_termination":
                last_step = self._apply_chimeric_step_filter(sample_data, step_name, terminated_set)
            elif step_config == "classify_chimeric_exonized":
                last_step = self._apply_chimeric_step_filter(sample_data, step_name, exonized_set)
            elif step_config == "classify_chimeric_exonic":
                last_step = self._apply_chimeric_step_filter(sample_data, step_name, exonic_set)

        final_paths = self._finalize_outputs(sample_data, last_step)

        write_filtering_stats(self.output_dir, self.samples)
        
        create_te_summary(self.output_dir, self.samples, te_global,
                         reference_gtf, gffcompare_annotated_gtf, self.config,
                         pc_supported_transcripts, multi_exon_tids,
                         all_supported_transcripts)

        logging.info(f"TE Classification completed. Results in: {self.output_dir}")
        return final_paths, _step_stats.copy()


def run_te_classification_pipeline_new(samples_data_list_with_counts, merged_assembly_gtf_path, 
                                      config, main_output_dir):
    classifier = TEClassifier(config, samples_data_list_with_counts, 
                             merged_assembly_gtf_path, main_output_dir)
    return classifier.run()

def regenerate_te_summary_with_deseq2(classification_dir, config):
    """
    Regenerate TE_summary.tsv after DESeq2 analysis has completed.
    This ensures the summary includes DESeq2 significance, padj, and log2FoldChange values.
    """
    logging.info("Regenerating TE_summary.tsv with DESeq2 results...")
    
    summary_file = os.path.join(classification_dir, "TE_summary.tsv")
    if not os.path.exists(summary_file):
        logging.warning(f"TE_summary.tsv not found at {summary_file}. Cannot regenerate.")
        return
    
    import pandas as pd
    df = pd.read_csv(summary_file, sep='\t')
    
    deseq2_data = _load_deseq2_results(config)
    
    if not deseq2_data:
        logging.warning("No DESeq2 results loaded. TE_summary.tsv will not be updated with significance data.")
        return
    
    for col in ['Significance', 'Padj', 'Log2FoldChange']:
        key = col.lower() if col == 'Significance' else 'padj' if col == 'Padj' else 'log2FoldChange'
        df[col] = df['TE_name'].apply(lambda te: deseq2_data.get(te, {}).get(key, 'NA'))
    
    df.to_csv(summary_file, sep='\t', index=False)
    logging.info(f"Updated TE_summary.tsv with DESeq2 results for {len(deseq2_data)} TEs")
