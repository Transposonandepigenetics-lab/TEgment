import re
import logging
from collections import defaultdict
from pathlib import Path
import pandas as pd
from multiprocessing import Pool, cpu_count
from functools import lru_cache
import os
import mmap

logger = logging.getLogger(__name__)

class GTFError(Exception):
    pass

class GTFParser:
    ATTRIBUTE_PATTERNS = [
        re.compile(r'(\w+)\s+"([^"]+)"'),
        re.compile(r'(\w+)=([^;]+)'),
        re.compile(r'(\w+)\s+([^;]+)')
    ]
    
    GENE_TYPE_KEYS = ['gene_type', 'gene_biotype', 'biotype', 'gbkey']
    TRANSCRIPT_TYPE_KEYS = ['transcript_type', 'transcript_biotype']
    
    @staticmethod
    @lru_cache(maxsize=10000)
    def parse_attributes_cached(attr_str):
        """Cached version of parse_attributes for repeated attribute strings."""
        return GTFParser.parse_attributes(attr_str)
    
    @staticmethod
    def parse_attributes(attr_str):
        attributes = {}
        for part in attr_str.strip().split(';'):
            if not (part := part.strip()):
                continue
            
            for pattern in GTFParser.ATTRIBUTE_PATTERNS:
                if match := pattern.match(part):
                    key, value = match.groups()
                    attributes[key] = value.strip('"')
                    break
            else:
                if ' ' not in part and '=' not in part:
                    attributes[part] = True
        return attributes
    
    @staticmethod
    def get_attribute(attrs, primary, fallbacks=None):
        if primary in attrs:
            return attrs[primary]
        if fallbacks:
            for fallback in fallbacks:
                if fallback in attrs:
                    return attrs[fallback]
        return None
    
    @staticmethod
    def parse_line(line_num, line):
        if line.startswith('#') or not line.strip():
            return None
            
        fields = line.strip().split('\t')
        if len(fields) < 9:
            logger.warning(f"Line {line_num}: insufficient fields ({len(fields)})")
            return None
            
        try:
            attrs = GTFParser.parse_attributes(fields[8])
            record = {
                'seqname': fields[0],
                'source': fields[1],
                'feature': fields[2].lower(),
                'start': int(fields[3]),
                'end': int(fields[4]),
                'score': None if fields[5] == '.' else fields[5],
                'strand': fields[6],
                'frame': None if fields[7] == '.' else fields[7],
                'attributes_str': fields[8],
                'attributes': attrs,
                'line_number': line_num,
                'gene_id': attrs.get('gene_id'),
                'gene_name': attrs.get('gene_name') or attrs.get('gene') or attrs.get('Name'),
                'transcript_id': attrs.get('transcript_id') or attrs.get('ID') or attrs.get('Parent'),
                'transcript_name': attrs.get('transcript_name'),
                'gene_type': None,
                'transcript_type': None
            }
            
            for key in GTFParser.GENE_TYPE_KEYS:
                if value := attrs.get(key):
                    record['gene_type'] = str(value).replace(" ", "_").lower()
                    break
            
            for key in GTFParser.TRANSCRIPT_TYPE_KEYS:
                if value := attrs.get(key):
                    record['transcript_type'] = str(value).replace(" ", "_").lower()
                    break
            
            if record['feature'] == 'transcript' and fields[8].strip().startswith('ID=') and not record['gene_id']:
                if parent := attrs.get('Parent'):
                    if not re.match(r'.*\.\d+$', parent):
                        record['gene_id'] = parent
                    
            return record
            
        except ValueError:
            return None
        except Exception as e:
            logger.error(f"Line {line_num}: unexpected parsing error - {e}")
            return None

def _parse_chunk(args):
    """Worker function for parallel processing of GTF chunks."""
    lines, start_line_num, features = args
    results = []
    for i, line in enumerate(lines):
        record = GTFParser.parse_line(start_line_num + i, line)
        if record and (not features or record['feature'] in features):
            results.append(record)
    return results

def read_gtf(gtf_path, features=None, progress_interval=100000, use_parallel=None, chunk_size=50000, num_workers=None):
    gtf_path_obj = Path(gtf_path)
    if not gtf_path_obj.exists():
        raise GTFError(f"GTF file not found: {gtf_path_obj}")
    
    if features:
        features = {f.lower() for f in features}
    
    file_size = gtf_path_obj.stat().st_size
    
    if use_parallel is None:
        use_parallel = file_size > 50_000_000 
    
    logger.info(f"Parsing GTF: {gtf_path_obj} ({file_size / 1_000_000:.1f} MB, parallel={use_parallel})")
    
    if not use_parallel:
        line_count = 0
        parsed_count = 0
        try:
            with open(gtf_path_obj, 'r') as f:
                for line_num, line_content in enumerate(f, 1):
                    line_count = line_num
                    if progress_interval and line_count % progress_interval == 0:
                        logger.info(f"Processed {line_count} lines")
                        
                    record = GTFParser.parse_line(line_num, line_content)
                    if record and (not features or record['feature'] in features):
                        parsed_count += 1
                        yield record
                        
        except Exception as e:
            logger.error(f"Error reading GTF file {gtf_path_obj}: {e}")
            raise GTFError(f"Error reading GTF file {gtf_path_obj}: {e}")
        
        logger.info(f"Completed parsing {gtf_path_obj}: {line_count} lines, {parsed_count} records yielded.")
    else:
        if num_workers is None:
            num_workers = int(os.environ.get('GTF_PARSER_WORKERS', cpu_count()))
        else:
            num_workers = min(num_workers, cpu_count())
        
        logger.info(f"Using {num_workers} workers for parallel processing")
        
        try:
            with open(gtf_path_obj, 'r') as f:
                chunk = []
                chunk_start_line = 1
                line_count = 0
                parsed_count = 0
                
                with Pool(num_workers) as pool:
                    for line_num, line in enumerate(f, 1):
                        line_count = line_num
                        chunk.append(line)
                        
                        if len(chunk) >= chunk_size:
                            result = pool.apply_async(_parse_chunk, [(chunk, chunk_start_line, features)])
                            for record in result.get():
                                parsed_count += 1
                                yield record
                            
                            if progress_interval and line_count % progress_interval == 0:
                                logger.info(f"Processed {line_count} lines, yielded {parsed_count} records")
                            
                            chunk = []
                            chunk_start_line = line_num + 1
                    
                    if chunk:
                        for record in _parse_chunk((chunk, chunk_start_line, features)):
                            parsed_count += 1
                            yield record
                
                logger.info(f"Completed parallel parsing: {line_count} lines, {parsed_count} records yielded.")
                
        except Exception as e:
            logger.error(f"Error in parallel GTF parsing: {e}")
            raise GTFError(f"Error in parallel GTF parsing: {e}")

def gtf_to_dataframe(gtf_path, features=None, columns=None):
    records = list(read_gtf(gtf_path, features=features))
    df = pd.DataFrame(records)
    
    if df.empty:
        logger.warning(f"Parsing {gtf_path} resulted in an empty DataFrame.")
        return pd.DataFrame(columns=columns if columns else [])
        
    if columns:
        for col in columns:
            if col not in df.columns:
                df[col] = pd.NA
        return df[columns]
        
    return df

def extract_gene_info(gtf_path):
    genes = {}
    
    for record in read_gtf(gtf_path, features=['gene']):
        gene_id = record.get('gene_id')
        if not gene_id:
            logger.debug(f"Skipping gene record at line {record['line_number']} due to missing gene_id.")
            continue
            
        if gene_id not in genes:
            genes[gene_id] = {
                'gene_id': gene_id,
                'gene_name': record.get('gene_name'),
                'gene_type': record.get('gene_type'),
                'seqname': record['seqname'],
                'start': record['start'],
                'end': record['end'],
                'strand': record['strand'],
                'source': record['source']
            }
        else:
            current_gene_entry = genes[gene_id]
            if not current_gene_entry['gene_name'] and record.get('gene_name'):
                current_gene_entry['gene_name'] = record.get('gene_name')
            if not current_gene_entry['gene_type'] and record.get('gene_type'):
                current_gene_entry['gene_type'] = record.get('gene_type')
            current_gene_entry['start'] = min(current_gene_entry['start'], record['start'])
            current_gene_entry['end'] = max(current_gene_entry['end'], record['end'])
    
    if not genes:
        logger.info(f"No 'gene' features found in {gtf_path}. Attempting to infer gene information from other features.")
        temp_gene_data_aggregator = defaultdict(lambda: {
            'gene_name_set': set(), 'gene_type_set': set(), 'seqname_set': set(),
            'strand_set': set(), 'source_set': set(), 
            'min_coord': float('inf'), 'max_coord': float('-inf')
        })
        
        for record in read_gtf(gtf_path):
            gene_id = record.get('gene_id')
            if not gene_id:
                continue
                
            agg_entry = temp_gene_data_aggregator[gene_id]
            if record.get('gene_name'): agg_entry['gene_name_set'].add(record['gene_name'])
            if record.get('gene_type'): agg_entry['gene_type_set'].add(record['gene_type'])
            agg_entry['seqname_set'].add(record['seqname'])
            agg_entry['strand_set'].add(record['strand'])
            agg_entry['source_set'].add(record['source'])
            agg_entry['min_coord'] = min(agg_entry['min_coord'], record['start'])
            agg_entry['max_coord'] = max(agg_entry['max_coord'], record['end'])
            
        for gene_id, data in temp_gene_data_aggregator.items():
            gene_name = min(data['gene_name_set']) if data['gene_name_set'] else None
            gene_type = min(data['gene_type_set']) if data['gene_type_set'] else None
            seqname = min(data['seqname_set']) if data['seqname_set'] else None
            strand = min(data['strand_set']) if data['strand_set'] else None
            
            if len(data['seqname_set']) > 1: logger.warning(f"Gene {gene_id} (inferred) spans multiple contigs: {data['seqname_set']}")
            if len(data['strand_set']) > 1: logger.warning(f"Gene {gene_id} (inferred) has multiple strands: {data['strand_set']}")

            genes[gene_id] = {
                'gene_id': gene_id,
                'gene_name': gene_name,
                'gene_type': gene_type,
                'seqname': seqname,
                'start': data['min_coord'],
                'end': data['max_coord'],
                'strand': strand,
                'source': ','.join(sorted(list(data['source_set'])))
            }
            
    return pd.DataFrame(list(genes.values())) if genes else pd.DataFrame()

def gtf_to_bed(gtf_path, features, bed_path, name_attr='gene_id', 
               score_attr=None, include_strand=True):
    if isinstance(features, str):
        features = [features.lower()]
    else:
        features = [f.lower() for f in features]
    
    logger.info(f"Converting features {features} from {gtf_path} to BED file: {bed_path}")
    
    bed_path_obj = Path(bed_path)
    bed_path_obj.parent.mkdir(parents=True, exist_ok=True)
    
    name_fallbacks = ['transcript_id', 'gene_name', 'ID', 'Parent']
    
    written_lines = 0
    with open(bed_path_obj, 'w') as f_out:
        for i, record in enumerate(read_gtf(gtf_path, features=features)):
            name = GTFParser.get_attribute(record['attributes'], name_attr, name_fallbacks)
            if not name:
                name = f"{record['feature']}_{record.get('line_number', i+1)}"
            
            score = '0'
            if score_attr:
                score_val_from_attrs = GTFParser.get_attribute(record['attributes'], score_attr)
                if score_val_from_attrs is not None:
                    try:
                        score = str(int(float(score_val_from_attrs)))
                    except ValueError:
                        logger.debug(f"Cannot convert score '{score_val_from_attrs}' to int for {name}. Using '0'.")
                        pass
            
            bed_line_parts = [
                record['seqname'],
                str(record['start'] - 1),
                str(record['end']),
                name,
                score
            ]
            
            if include_strand:
                bed_line_parts.append(record['strand'])
                
            f_out.write('\t'.join(bed_line_parts) + '\n')
            written_lines += 1
    logger.info(f"Successfully wrote {written_lines} records to {bed_path_obj}")


def count_transcript_exons(gtf_paths, num_workers=None):
    if isinstance(gtf_paths, (str, Path)):
        gtf_paths = [Path(gtf_paths)]
    else:
        gtf_paths = [Path(p) for p in gtf_paths]
        
    exon_counts_per_transcript = defaultdict(int)
    
    for gtf_file_path in gtf_paths:
        if not gtf_file_path.exists() or gtf_file_path.stat().st_size == 0:
            logger.warning(f"GTF file {gtf_file_path} is empty or does not exist. Skipping.")
            continue
        
        file_size = gtf_file_path.stat().st_size
        logger.info(f"Counting exons in {gtf_file_path} ({file_size / 1_000_000:.1f} MB)...")
        
        use_parallel = file_size > 50_000_000
        
        for record in read_gtf(gtf_file_path, features=['exon'], use_parallel=use_parallel, num_workers=num_workers):
            if transcript_id := record.get('transcript_id'):
                exon_counts_per_transcript[transcript_id] += 1
                
    logger.info(f"Finished counting exons: {len(exon_counts_per_transcript)} transcripts")
    return exon_counts_per_transcript

def extract_features_to_bed(gtf_path, output_paths_dict):
    logger.info(f"Extracting features from {gtf_path} to multiple BED files based on `output_paths_dict`.")
    
    transcript_cds_boundaries = defaultdict(lambda: {
        'chr': None, 'strand': None, 
        'min_cds_start': float('inf'), 'max_cds_end': float('-inf')
    })
    
    transcript_boundaries = defaultdict(lambda: {'start': float('inf'), 'end': float('-inf')})
    logger.debug("Preliminary Pass: Determining transcript boundaries.")
    for record in read_gtf(gtf_path, features=['exon']):
        transcript_id = record.get('transcript_id')
        if not transcript_id:
            continue
        bounds = transcript_boundaries[transcript_id]
        bounds['start'] = min(bounds['start'], record['start'])
        bounds['end'] = max(bounds['end'], record['end'])

    logger.debug("Pass 1: Determining CDS boundaries for all transcripts.")
    for record in read_gtf(gtf_path, features=['cds', 'CDS']):
        transcript_id = record.get('transcript_id')
        if not transcript_id:
            logger.debug(f"CDS record at line {record['line_number']} lacks transcript_id. Skipping.")
            continue
        
        bounds = transcript_cds_boundaries[transcript_id]
        if bounds['chr'] is None:
            bounds['chr'] = record['seqname']
            bounds['strand'] = record['strand']
        
        bounds['min_cds_start'] = min(bounds['min_cds_start'], record['start'])
        bounds['max_cds_end'] = max(bounds['max_cds_end'], record['end'])
    logger.debug(f"Pass 1 finished. Found CDS boundaries for {len(transcript_cds_boundaries)} transcripts.")

    file_handles = {}
    try:
        for key, path_str in output_paths_dict.items():
            if key not in ['pc', 'lncrna', 'utr5', 'utr3']:
                logger.warning(f"Unknown key '{key}' in output_paths_dict. Skipping path '{path_str}'.")
                continue
            bed_file_path = Path(path_str)
            bed_file_path.parent.mkdir(parents=True, exist_ok=True)
            file_handles[key] = open(bed_file_path, 'w')
        logger.debug("Pass 2: Classifying exons and UTRs, writing to BED files.")
        for record in read_gtf(gtf_path, features=['exon', 'utr', 'UTR']):
            bed_name = record.get('transcript_id', f"{record['feature']}_{record['line_number']}")
            bed_line = '\t'.join([
                record['seqname'], str(record['start'] - 1), str(record['end']),
                bed_name, '0', record['strand']
            ]) + '\n'
            
            feature_type = record['feature']
            gene_type = record.get('gene_type', '')
            transcript_id = record.get('transcript_id')

            if feature_type == 'exon':
                if 'protein_coding' in gene_type and 'pc' in file_handles:
                    file_handles['pc'].write(bed_line)
                elif any(lnc_keyword in gene_type for lnc_keyword in ['lncrna', 'lincrna', 'ncrna']) and 'lncrna' in file_handles:
                    file_handles['lncrna'].write(bed_line)
            
            elif feature_type == 'utr' and transcript_id in transcript_cds_boundaries:
                cds_info = transcript_cds_boundaries[transcript_id]
                if cds_info['min_cds_start'] == float('inf'):
                    logger.debug(f"UTR for transcript {transcript_id} (line {record['line_number']}) skipped: no CDS info found for this transcript.")
                    continue

                strand = record['strand']
                feature_start = record['start']
                feature_end = record['end']
                
                is_5_prime_utr = False
                is_3_prime_utr = False

                if strand == '+':
                    if feature_end < cds_info['min_cds_start']: is_5_prime_utr = True
                    elif feature_start > cds_info['max_cds_end'] and feature_end == transcript_boundaries[transcript_id]['end']: is_3_prime_utr = True
                elif strand == '-':
                    if feature_start > cds_info['max_cds_end']: is_5_prime_utr = True
                    elif feature_end < cds_info['min_cds_start'] and feature_start == transcript_boundaries[transcript_id]['start']: is_3_prime_utr = True
                
                if is_5_prime_utr and 'utr5' in file_handles:
                    file_handles['utr5'].write(bed_line)
                elif is_3_prime_utr and 'utr3' in file_handles:
                    file_handles['utr3'].write(bed_line)
            elif feature_type == 'utr':
                 logger.debug(f"UTR record at line {record['line_number']} for transcript '{transcript_id}' skipped (no transcript_id or no CDS info).")
        logger.info("Pass 2 finished.")

    except IOError as e:
        logger.error(f"IOError during feature extraction to BED: {e}")
        raise GTFError(f"IOError during feature extraction: {e}")
    except Exception as e:
        logger.error(f"Unexpected error during feature extraction: {e}")
        raise GTFError(f"Unexpected error: {e}")
    finally:
        for handle in file_handles.values():
            if handle and not handle.closed:
                handle.close()
    logger.info("Finished extracting features to BED files.")


def get_rrna_coordinates(gtf_path, accepted_gene_types=None, accepted_feature_types=None):
    if accepted_gene_types is None:
        accepted_gene_types = {'rrna', 'rrna_pseudogene', 'ribosomal_rna'}
    else:
        accepted_gene_types = {gt.lower() for gt in accepted_gene_types}
        
    if accepted_feature_types is None:
        accepted_feature_types = {'gene', 'transcript', 'exon', 'rrna_gene', 'rrna'}
    else:
        accepted_feature_types = {ft.lower() for ft in accepted_feature_types}
    
    rrna_genomic_coordinates = []
    
    logger.info(f"Extracting rRNA coordinates from {gtf_path} using gene_types: {accepted_gene_types} and feature_types: {accepted_feature_types}")
    
    num_rrna_records_found = 0
    for record in read_gtf(gtf_path):
        feature_from_record = record['feature']
        gene_type_from_record = record.get('gene_type', '')
        
        is_rrna_related = False
        if gene_type_from_record in accepted_gene_types and \
           feature_from_record in {'gene', 'exon', 'transcript'}:
            is_rrna_related = True
        elif feature_from_record in accepted_feature_types and \
             feature_from_record not in {'gene', 'exon', 'transcript'}:
            is_rrna_related = True

        if is_rrna_related:
            rrna_genomic_coordinates.append((
                record['seqname'],
                record['start'] - 1,
                record['end']
            ))
            num_rrna_records_found += 1
            
    logger.info(f"Found {num_rrna_records_found} rRNA-related coordinate entries in {gtf_path}.")
    return rrna_genomic_coordinates