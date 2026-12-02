import pandas as pd
import os
import glob
import time
import sys
import gzip
import argparse
from tqdm import tqdm
import warnings

# Visualization Imports
import matplotlib
matplotlib.use('Agg') # Key for running on servers without a display
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# Import sibling module for internal calling
from phgtools.modules import hvcf2bed

#######################################################################################################
#                                      HELPER FUNCTIONS
#######################################################################################################

def extract_chr_list(bed_file, genotype_group_sort_hash):
    chr_list = []
    reference_genotype = next(genotype for genotype, info in genotype_group_sort_hash.items() if info['Group'] == 'Reference')
    
    # Handle filename variations
    base_name = os.path.basename(bed_file)
    dir_name = os.path.dirname(bed_file)
    
    # Construct reference filename pattern
    # Assuming bed_file format is {genotype}.h.bed
    current_genotype = next(iter(genotype_group_sort_hash))
    reference_bed_file = bed_file.replace(current_genotype, reference_genotype)

    if not os.path.exists(reference_bed_file):
        # Fallback: try to construct it manually if replace failed
        reference_bed_file = os.path.join(dir_name, f"{reference_genotype}.h.bed")
        if not os.path.exists(reference_bed_file):
             raise FileNotFoundError(f"Reference BED file not found: {reference_bed_file}")
    
    with open(reference_bed_file, 'r') as bed_f:
        header_skipped = False
        for line in bed_f:
            if line.startswith('#'): continue
            if not header_skipped:
                header_skipped = True
                continue
            
            chr_name = line.split('\t')[0]
            if chr_name not in chr_list:
                chr_list.append(chr_name)
            
    return chr_list

def read_and_validate_grouped_file(grouped_file, verbose=False):
    try:
        df_grouped_validate = pd.read_csv(grouped_file, sep=r'\s+', engine='python')
        # Strip whitespace
        df_grouped_validate = df_grouped_validate.apply(lambda x: x.str.strip() if x.dtype == "object" else x)
        
        required_cols = ['Sort', 'Genotype', 'Group']
        if not all(col in df_grouped_validate.columns for col in required_cols):
            raise ValueError(f"Grouped file must contain columns: {required_cols}")
        
        duplicates = df_grouped_validate[df_grouped_validate['Genotype'].duplicated(keep=False)]
        if not duplicates.empty:
            raise ValueError(f"Duplicate genotypes found: {duplicates['Genotype'].unique().tolist()}")
        
        reference_count = (df_grouped_validate['Group'] == 'Reference').sum()
        if reference_count == 0:
            raise ValueError("Grouped file must contain at least one sample with Group='Reference'")
        
        if verbose:
            print(f"Found {len(df_grouped_validate)} unique genotypes")
        
        genotype_group_sort_hash = df_grouped_validate.set_index('Genotype')[['Group', 'Sort']].to_dict(orient='index')

    except Exception as e:
        print(f"\nERROR reading grouped file: {grouped_file}")
        print("Expected format: Sort <tab> Genotype <tab> Group")
        raise ValueError(f"Error reading grouped file: {e}")
    
    return genotype_group_sort_hash

# Kelly's 22 colours of maximum contrast without white and black (black is reserved for the reference),
# ordered so that the first ones are the most distinct from each other.
DONOR_PALETTE = [
    '#F3C300', '#875692', '#F38400', '#A1CAF1', '#BE0032', '#C2B280', '#848482', '#008856',
    '#E68FAC', '#0067A5', '#F99379', '#604E97', '#F6A600', '#B3446C', '#DCD300', '#882D17',
    '#8DB600', '#654522', '#E25822', '#2B3D26',
]


def _extra_colors(n):
    """n further distinct colours (never repeating) for pangenomes larger than DONOR_PALETTE."""
    import colorsys
    out = []
    for i in range(n):
        h = (i * 0.618033988749895) % 1.0          # golden-ratio hue steps
        l = 0.45 if i % 2 == 0 else 0.65
        r, g, b = colorsys.hls_to_rgb(h, l, 0.75)
        out.append('#{:02X}{:02X}{:02X}'.format(int(r * 255), int(g * 255), int(b * 255)))
    return out


def add_colors_to_hapIDs(genotype_group_sort_hash):
    """Colour per donor genotype: black for the reference, one distinct colour per pangenome genotype.

    Imputed genotypes get no colour of their own (their rows are coloured by donor), so they do not use up
    palette slots. Colours never repeat: beyond the fixed palette, extra distinct colours are generated.
    """
    pangenomes = sorted((g for g, info in genotype_group_sort_hash.items() if info['Group'] == 'Pangenome'),
                        key=lambda g: genotype_group_sort_hash[g]['Sort'])
    palette = DONOR_PALETTE + _extra_colors(max(0, len(pangenomes) - len(DONOR_PALETTE)))

    hapID_color_map = {}
    for genotype, info in genotype_group_sort_hash.items():
        if info['Group'] == 'Reference':
            hapID_color_map[genotype] = '#000000'
    for genotype, color in zip(pangenomes, palette):
        hapID_color_map[genotype] = color
    for genotype, info in genotype_group_sort_hash.items():
        if info['Group'] == 'Imputed':
            hapID_color_map[genotype] = '#CCCCCC'   # not used for drawing; keeps the genotype in the plot order

    return hapID_color_map

def resolve_symlink_target(vcf_folder, symlink_path):
    if not os.path.islink(symlink_path):
        return None

    link_target = os.readlink(symlink_path)
    if os.path.isabs(link_target):
        if os.path.exists(link_target):
            return link_target
        return None

    symlink_dir = os.path.dirname(symlink_path) or vcf_folder
    candidate = os.path.normpath(os.path.join(symlink_dir, link_target))
    if os.path.exists(candidate):
        return candidate

    base_folder = os.path.abspath(vcf_folder)
    while True:
        candidate = os.path.normpath(os.path.join(base_folder, link_target))
        if os.path.exists(candidate):
            return candidate
        parent = os.path.dirname(base_folder)
        if parent == base_folder:
            break
        base_folder = parent

    return None


def find_hvcf_files(vcf_folder, genotype_group_sort_hash):
    hvcf_files = {}
    for genotype in genotype_group_sort_hash.keys():
        vcf_file_gz = os.path.join(vcf_folder, f"{genotype}.h.vcf.gz")
        vcf_file_plain = os.path.join(vcf_folder, f"{genotype}.h.vcf")
        resolved = None

        if os.path.exists(vcf_file_gz):
            resolved = vcf_file_gz
        elif os.path.islink(vcf_file_gz):
            resolved = resolve_symlink_target(vcf_folder, vcf_file_gz)
        elif os.path.exists(vcf_file_plain):
            resolved = vcf_file_plain
        elif os.path.islink(vcf_file_plain):
            resolved = resolve_symlink_target(vcf_folder, vcf_file_plain)

        if resolved and os.path.exists(resolved):
            hvcf_files[genotype] = resolved
            continue

        # Fallback: search recursively for matching genome files under the provided folder
        search_pattern = os.path.join(vcf_folder, '**', f'{genotype}.h.vcf*')
        matches = glob.glob(search_pattern, recursive=True)
        if matches:
            # Prefer compressed .gz files if available
            gz_matches = [m for m in matches if m.endswith('.h.vcf.gz')]
            plain_matches = [m for m in matches if m.endswith('.h.vcf')]
            if gz_matches:
                hvcf_files[genotype] = sorted(gz_matches)[0]
                continue
            if plain_matches:
                hvcf_files[genotype] = sorted(plain_matches)[0]
                continue

        raise FileNotFoundError(f"VCF file not found for genotype: {genotype} in {vcf_folder}")
    
    return hvcf_files

def hvcf_to_bed(genotype_group_sort_hash, hvcf_files, verbose=False):
    genotypes = genotype_group_sort_hash.keys()
    bed_files = {}
    
    for genotype in genotypes:
        vcf_file = hvcf_files[genotype]
        # Handle both .gz and plain for output name
        if vcf_file.endswith('.h.vcf.gz'):
            bed_file = vcf_file.replace('.h.vcf.gz', '.h.bed')
        else:
            bed_file = vcf_file.replace('.h.vcf', '.h.bed')
        
        # Check if BED file already exists and is valid
        if os.path.exists(bed_file):
            try:
                open_func = gzip.open if bed_file.endswith('.gz') else open
                mode = 'rt' if bed_file.endswith('.gz') else 'r'
                
                with open_func(bed_file, mode) as f:
                    valid_format = True
                    lines_checked = 0
                    for line in f:
                        if line.startswith('#'): continue
                        parts = line.strip().split('\t')
                        if len(parts) != 10:
                            valid_format = False
                            break
                        lines_checked += 1
                        if lines_checked >= 3: break
                    
                    if valid_format and lines_checked >= 1: # At least one line is fine
                        if verbose: print(f"INFO: Reusing existing BED file: {bed_file}")
                        bed_files[genotype] = bed_file
                        continue
            except Exception:
                pass # Fall through to regeneration
            
            if verbose: print(f"Regenerating invalid BED: {bed_file}")
            os.remove(bed_file)

        if verbose: print(f"Converting {vcf_file} to BED...")
        
        # --- INTERNAL CALL TO HVCF2BED MODULE ---
        # Instead of os.system, we call the imported main function directly
        # Arguments: [folder, genome_name]
        try:
            folder = os.path.dirname(vcf_file)
            hvcf2bed.main([folder, genotype])
        except Exception as e:
             raise RuntimeError(f"Error converting {genotype}: {e}")

        bed_files[genotype] = bed_file

    return bed_files

def read_hap_clusters(path):
    """hap_clusters.tsv from `phgtools hapclusters` -> {hapID: cluster_id}."""
    hap2cluster = {}
    with open(path) as f:
        header = None
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if header is None:
                header = {name: i for i, name in enumerate(parts)}
                continue
            hap2cluster[parts[header['hapID']]] = parts[header['cluster_id']]
    return hap2cluster


def expand_carriers_by_cluster(carriers, hap2cluster):
    """checksum -> carriers of every haplotype in the same cluster (near-identical haplotypes count as one)."""
    by_cluster = {}
    for hap, gens in carriers.items():
        c = hap2cluster.get(hap)
        if c is not None:
            by_cluster.setdefault(c, set()).update(gens)
    expanded = {}
    for hap, gens in carriers.items():
        c = hap2cluster.get(hap)
        expanded[hap] = by_cluster[c] if c is not None else gens
    # imputed haplotypes are pangenome haplotypes, but keep any listed only in the cluster file
    for hap, c in hap2cluster.items():
        if hap not in expanded and c in by_cluster:
            expanded[hap] = by_cluster[c]
    return expanded


def conserve_blocks(rows, carriers, preference, sort_order, exact_carriers=None):
    """Relabel one imputed genotype's path so that the donor changes as few times as possible.

    rows: list of dicts of ONE chromosome, sorted by ref_start, each with 'checksum' and 'donor_genome'.
    carriers: checksum -> set of genotypes (Reference/Pangenome) carrying exactly that haplotype.
    preference: genotype -> score used to break ties (higher first), e.g. how often it is compatible genome-wide.

    Left-to-right greedy: keep the set of genotypes compatible with every range of the current block and extend
    the block while that set stays non-empty. Extending each block as far as possible gives the minimum number of
    blocks, i.e. the minimum number of donor changes. Each block is labelled with its most preferred compatible
    genotype. Returns (rows relabelled, list of blocks).
    """
    if not rows:
        return rows, []

    def options(r):
        return carriers.get(r['checksum']) or {r['donor_genome']}

    def pick(cands):
        return sorted(cands, key=lambda g: (-preference.get(g, 0), sort_order.get(g, 10**9), g))[0]

    blocks = []
    start, current = 0, set(options(rows[0]))
    for i in range(1, len(rows)):
        common = current & options(rows[i])
        if common:
            current = common
        else:
            blocks.append((start, i - 1, current))
            start, current = i, set(options(rows[i]))
    blocks.append((start, len(rows) - 1, current))

    block_info = []
    for b_start, b_end, cands in blocks:
        donor = pick(cands)
        near = 0
        for r in rows[b_start:b_end + 1]:
            r['donor_genome'] = donor
            r['alternatives'] = ','.join(sorted(cands, key=lambda g: sort_order.get(g, 10**9)))
            # with clusters: does the donor carry the exact imputed haplotype, or only a near-identical one?
            r['exact_match'] = exact_carriers is None or donor in exact_carriers.get(r['checksum'], {donor})
            near += not r['exact_match']
        info = {
            'chr': rows[b_start]['chr'], 'ref_start': rows[b_start]['ref_start'], 'ref_end': rows[b_end]['ref_end'],
            'n_ranges': b_end - b_start + 1, 'donor_genome': donor,
            'compatible_genotypes': rows[b_start]['alternatives'],
        }
        if exact_carriers is not None:
            info['n_ranges_near_identical'] = near
        block_info.append(info)
    return rows, block_info


def _changes(labels):
    return sum(1 for a, b in zip(labels, labels[1:]) if a != b)


def generate_df(bed_files, hapID_color_map, genotype_group_sort_hash, hvcfs_folder, verbose=False,
                conserve=False, hap_clusters=None, suffix=''):
    data_rows = []
    
    donor_color_map = {}
    for genotype, info in genotype_group_sort_hash.items():
        if info['Group'] in ['Pangenome', 'Reference']:
            donor_color_map[genotype] = hapID_color_map[genotype]
    
    for genotype, bed_file in tqdm(bed_files.items(), desc="Processing BED files", disable=not verbose):
        if not os.path.exists(bed_file): continue
        
        group_status = genotype_group_sort_hash[genotype]['Group']
        open_func = gzip.open if bed_file.endswith('.gz') else open
        mode = 'rt' if bed_file.endswith('.gz') else 'r'
        
        with open_func(bed_file, mode) as f:
            header_skipped = False
            for line in f:
                if line.startswith('#'): continue
                parts = line.strip().split('\t')
                if len(parts) != 10:
                    continue
                # Skip a non-comment header line if it exists
                if not header_skipped and parts[0].lower() == 'chrom':
                    header_skipped = True
                    continue
                header_skipped = True
                
                chrom = parts[6]
                ref_start = int(parts[7])
                ref_end = int(parts[8])
                donor_genome = parts[5]

                data_rows.append({
                    'Genotype': genotype,
                    'group': group_status,
                    'chr': chrom,
                    'ref_start': ref_start,
                    'ref_end': ref_end,
                    'checksum': parts[4],
                    'donor_genome': donor_genome,
                    'alternatives': donor_genome,
                })

    output_dir = os.path.join(hvcfs_folder, "plots")
    if conserve:
        # every Reference/Pangenome genotype that carries each haplotype (same checksum = same sequence)
        carriers = {}
        for r in data_rows:
            if r['group'] in ('Reference', 'Pangenome'):
                carriers.setdefault(r['checksum'], set()).add(r['Genotype'])
        sort_order = {g: info['Sort'] for g, info in genotype_group_sort_hash.items()}
        exact_carriers = None
        if hap_clusters:
            hap2cluster = read_hap_clusters(hap_clusters)
            exact_carriers = carriers
            carriers = expand_carriers_by_cluster(carriers, hap2cluster)
            print(f"--hap-clusters: {len(hap2cluster):,} haplotypes in {len(set(hap2cluster.values())):,} clusters")

        by_sample = {}
        for r in data_rows:
            if r['group'] == 'Imputed':
                by_sample.setdefault(r['Genotype'], {}).setdefault(r['chr'], []).append(r)

        all_blocks, stats = [], []
        for genotype, by_chr in by_sample.items():
            # tie-break: genotypes compatible with more of this sample's ranges (its closest relatives) first
            preference = {}
            for rows in by_chr.values():
                for r in rows:
                    for g in carriers.get(r['checksum']) or {r['donor_genome']}:
                        preference[g] = preference.get(g, 0) + 1
            before = after = n_rows = near = 0
            for chrom, rows in by_chr.items():
                rows.sort(key=lambda r: r['ref_start'])
                before += _changes([r['donor_genome'] for r in rows])
                _, blocks = conserve_blocks(rows, carriers, preference, sort_order, exact_carriers)
                after += _changes([r['donor_genome'] for r in rows])
                n_rows += len(rows)
                near += sum(not r.get('exact_match', True) for r in rows)
                for b in blocks:
                    b['Genotype'] = genotype
                all_blocks.extend(blocks)
            stats.append((genotype, n_rows, before, after, near))

        os.makedirs(output_dir, exist_ok=True)
        blocks_tsv = os.path.join(output_dir, "conserved_blocks_clustered.tsv" if hap_clusters else "conserved_blocks.tsv")
        cols = ['Genotype', 'chr', 'ref_start', 'ref_end', 'n_ranges', 'donor_genome', 'compatible_genotypes']
        if hap_clusters:
            cols.append('n_ranges_near_identical')
        pd.DataFrame(all_blocks, columns=cols).to_csv(blocks_tsv, sep='\t', index=False)
        mode = "--conserve-blocks --hap-clusters" if hap_clusters else "--conserve-blocks"
        print(f"\n{mode}: donor changes along the imputed paths")
        print(f"{'Genotype':<30}{'ranges':>8}{'before':>9}{'after':>9}" + (f"{'near-identical':>16}" if hap_clusters else ''))
        for genotype, n_rows, before, after, n_near in stats:
            print(f"{genotype:<30}{n_rows:>8}{before:>9}{after:>9}" + (f"{n_near:>16}" if hap_clusters else ''))
        if hap_clusters:
            print("near-identical = ranges whose donor carries a haplotype of the same cluster, not the exact one")
        print(f"Blocks written to: {blocks_tsv}\n")

    for r in data_rows:
        if r['group'] in ('Reference', 'Pangenome'):
            r['color'] = hapID_color_map[r['Genotype']]
        elif r['group'] == 'Imputed':
            r['color'] = donor_color_map.get(r['donor_genome'], '#CCCCCC')
        else:
            r['color'] = '#CCCCCC'

    df = pd.DataFrame(data_rows)

    if verbose:
        os.makedirs(output_dir, exist_ok=True)
        debug_tsv = os.path.join(output_dir, "haplotype_painting_debug_dataframe.tsv")
        df.to_csv(debug_tsv, sep='\t', index=False)
        print(f"Debug dataframe saved to: {debug_tsv}")

    return df

def plot_haplotype_painting(hvcfs_folder, chr_to_plot, chr_list, hapID_color_map, genotype_group_sort_hash, df, region_start, region_end, plot_pangenomes, figformat='png', verbose=False, suffix=''):
    base_output_dir = os.path.join(hvcfs_folder, "plots")
    os.makedirs(base_output_dir, exist_ok=True)

    chromosomes_to_process = chr_to_plot if chr_to_plot else chr_list

    for chrom in chromosomes_to_process:
        if region_start and region_end:
            chrom_output = os.path.join(base_output_dir, f"{chrom}_{region_start}-{region_end}_haplotype_painting{suffix}.{figformat}")
        else:
            chrom_output = os.path.join(base_output_dir, f"{chrom}_FULL_haplotype_painting{suffix}.{figformat}")

        start_time_chr = time.time()
        cdf = df[df['chr'] == chrom].copy()

        if region_start and region_end:
            cdf = cdf[(cdf['ref_start'] >= region_start) & (cdf['ref_end'] <= region_end)].copy()
        
        if not plot_pangenomes:
            genotypes_to_exclude = [g for g, info in genotype_group_sort_hash.items() if info['Group'] == 'Pangenome']
            cdf = cdf[~cdf['Genotype'].isin(genotypes_to_exclude)].copy()
        
        if cdf.empty:
            print(f"No data for {chrom}, skipping.")
            continue
            
        cdf['ref_start_Mbp'] = cdf['ref_start'] / 1e6
        cdf['ref_end_Mbp'] = cdf['ref_end'] / 1e6
        
        # Categorical sorting
        cdf['Genotype'] = pd.Categorical(cdf['Genotype'], categories=sorted(hapID_color_map.keys(), key=lambda x: genotype_group_sort_hash[x]['Sort']), ordered=True)
        cdf = cdf.sort_values('Genotype')
        
        num_genotypes = len(cdf['Genotype'].unique())
        
        # Dynamic figure sizing with better margins for small plots
        height = max(num_genotypes * 0.5, 5)  # Increased minimum
        chr_length_mbp = cdf['ref_end'].max() / 1e6
        width = max(chr_length_mbp / 100 + 5, 12)
        width = min(width, 30)
        
        # Extra space for small sample counts (to fit title/legend)
        if num_genotypes <= 3:
            height += 1.5
        
        fig, ax = plt.subplots(figsize=(width, height))
        yticks = []
        yticklabels = []

        genotypes_to_plot = [g for g in cdf['Genotype'].unique()]

        if verbose: print(f"Plotting chromosome {chrom} with {num_genotypes} sample(s)...")

        for idx, genotype in enumerate(tqdm(genotypes_to_plot, desc=f"Plotting {chrom}", unit="genotype", disable=not verbose)):
            y_pos = len(genotypes_to_plot) - idx - 1
            yticks.append(y_pos)
            yticklabels.append(genotype)
                    
            genotype_rows = cdf[cdf['Genotype'] == genotype]
            for _, row in genotype_rows.iterrows():
                ax.add_patch(mpatches.Rectangle(
                    (row['ref_start_Mbp'], y_pos - 0.4),
                    row['ref_end_Mbp'] - row['ref_start_Mbp'],
                    0.8,
                    facecolor=row['color'],
                    edgecolor='none'
                ))

        ax.set_yticks(yticks)
        ax.set_yticklabels(yticklabels, fontsize=10)
        ax.set_xlabel("Position (Mbp)", fontsize=12)
        title = f"{chrom} Haplotype Blocks"
        if suffix == '_conserved':
            title += " (conserved blocks: fewest donor changes)"
        elif suffix == '_clustered':
            title += " (conserved blocks over near-identical haplotype clusters)"
        ax.set_title(title, fontsize=14, pad=20)
        
        # Add padding to y-axis limits
        ax.set_ylim(-0.5, len(genotypes_to_plot) - 0.5)

        # Dynamic X limits with margins
        if not cdf.empty:
            x_min = cdf['ref_start_Mbp'].min()
            x_max = cdf['ref_end_Mbp'].max()
            x_range = x_max - x_min
            if x_range < 10:
                margin = x_range * 0.02
            elif x_range < 100: 
                margin = x_range * 0.02
            else: 
                margin = max(x_range * 0.01, 5.0)
            ax.set_xlim(x_min - margin, x_max + margin)

        # Legend
        legend_patches = []
        for genotype, color in hapID_color_map.items():
            group = genotype_group_sort_hash[genotype]['Group']
            if group in ['Reference', 'Pangenome']:
                legend_patches.append(mpatches.Patch(color=color, label=genotype))

        ax.legend(
            handles=legend_patches, 
            bbox_to_anchor=(1.02, 1), 
            loc='upper left', 
            borderaxespad=0.,
            fontsize=10
        )
        
        # Layout with warning suppression
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='.*Tight layout.*')
            try:
                plt.tight_layout(rect=[0.05, 0.05, 0.85, 0.95])
            except:
                plt.subplots_adjust(left=0.1, right=0.85, top=0.93, bottom=0.08)

        plt.savefig(chrom_output, format=figformat, dpi=300, bbox_inches='tight', pad_inches=0.3)
        plt.close()
        
        print(f"Plot saved: {chrom_output}")


#######################################################################################################
#                                          MAIN FUNCTION
#######################################################################################################

def main(args=None):
    if args is None:
        args = sys.argv[1:]

    # Define the example text for the help message
    example_text = '''
Example Keyfile Format (samples_list.txt):
-------------------------------------------------------
Sort    Genotype    Group
1       Col-0       Reference
2       Bla-1       Pangenome
3       Cvi-0       Pangenome
4       Ler0_1      Imputed   <-- Note: Use "Imputed", NOT "Imputated"
-------------------------------------------------------
Notes:
- 'Sort' controls the plotting order (y-axis, bottom to top).
- 'Group' must be one of: Reference, Pangenome, or Imputed.
    '''

    parser = argparse.ArgumentParser(
        description='Generate haplotype painting plots from h.vcf files',
        epilog=example_text,  # This adds the example at the bottom of the help
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument('--hvcf-folder', required=True, help='Path to folder containing h.vcf files')
    parser.add_argument('--samples-list', required=True, help='Path to grouped samples file (TSV with Sort, Genotype, Group columns)')
    parser.add_argument('-c', '--chromosome', nargs='+', default=None, help='Chromosome(s) to plot (e.g., chr1H chr2H)')
    parser.add_argument('-r', '--region', type=str, default=None, help='Region to plot in format START-END (e.g. 1000-2000)')
    parser.add_argument('-f', '--format', default='png', choices=['png', 'pdf', 'svg'], help='Output plot format (png, pdf, svg); default: png')
    parser.add_argument('--plot-pangenome-references', action='store_true', default=False, help='Include pangenome samples in plots')
    parser.add_argument('--conserve-blocks', action='store_true', default=False,
                        help='Paint imputed samples with the fewest donor changes: when several pangenome genotypes '
                             'carry the exact imputed haplotype, keep the same donor as long as possible instead of '
                             'the single SampleName written in the hVCF. Writes plots/conserved_blocks.tsv and '
                             'plots named *_haplotype_painting_conserved.*')
    parser.add_argument('--hap-clusters', default=None,
                        help='hap_clusters.tsv from `phgtools hapclusters`: near-identical haplotypes of a range '
                             '(same cluster) count as the same haplotype when conserving blocks. Implies '
                             '--conserve-blocks. Writes plots/conserved_blocks_clustered.tsv and '
                             '*_haplotype_painting_clustered.*')
    parser.add_argument('-v', '--verbose', action='store_true', default=False, help='Enable verbose output')

    parsed_args = parser.parse_args(args)

    # Check input file existence
    if not os.path.exists(parsed_args.samples_list):
        print(f"ERROR: Samples list file not found: {parsed_args.samples_list}")
        print(example_text) # Print the example if they fail this check
        sys.exit(1)

    region_start, region_end = None, None
    if parsed_args.region:
        try:
            region_parts = parsed_args.region.split('-')
            region_start = int(region_parts[0])
            region_end = int(region_parts[1])
        except:
            print("Region must be START-END")
            sys.exit(1)

    try:
        genotype_group_sort_hash = read_and_validate_grouped_file(parsed_args.samples_list, verbose=parsed_args.verbose)
        hapID_color_map = add_colors_to_hapIDs(genotype_group_sort_hash)
        hvcf_files = find_hvcf_files(parsed_args.hvcf_folder, genotype_group_sort_hash)
        
        bed_files = hvcf_to_bed(genotype_group_sort_hash, hvcf_files, verbose=parsed_args.verbose)
        
        if not bed_files:
            print("No valid BED files found/generated. Exiting.")
            sys.exit(1)

        chr_list = extract_chr_list(next(iter(bed_files.values())), genotype_group_sort_hash)
        
        if parsed_args.hap_clusters and not os.path.exists(parsed_args.hap_clusters):
            raise FileNotFoundError(f"--hap-clusters file not found: {parsed_args.hap_clusters}")
        conserve = parsed_args.conserve_blocks or bool(parsed_args.hap_clusters)
        suffix = '_clustered' if parsed_args.hap_clusters else ('_conserved' if conserve else '')

        df = generate_df(bed_files, hapID_color_map, genotype_group_sort_hash, parsed_args.hvcf_folder,
                         verbose=parsed_args.verbose, conserve=conserve, hap_clusters=parsed_args.hap_clusters,
                         suffix=suffix)

        plot_haplotype_painting(
            parsed_args.hvcf_folder, parsed_args.chromosome, chr_list, hapID_color_map,
            genotype_group_sort_hash, df, region_start, region_end,
            parsed_args.plot_pangenome_references, figformat=parsed_args.format,
            verbose=parsed_args.verbose, suffix=suffix
        )

    except Exception as e:
        print(f"An error occurred: {e}")
        if parsed_args.verbose:
            import traceback
            traceback.print_exc()
        sys.exit(1)

if __name__ == "__main__":
    main()