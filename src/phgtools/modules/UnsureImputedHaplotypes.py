import argparse
import sys
import os

def parse_args(args=None):
    parser = argparse.ArgumentParser(
        prog="phgtools mask-unsure-imputed-haplotypes",
        description="Mask imputed BED files with '.' where read support is too low, and optionally plot confidence.",
    )
    parser.add_argument("--imputed-bed", required=True, help="Path to the imputed .h.bed file (from PathFinder)")
    parser.add_argument("--read-mapping", required=True, help="Path to the read mapping text file (from MapKmers)")
    parser.add_argument("--output-bed", required=False, help="Path for the output masked BED file")
    parser.add_argument("--min-reads", type=int, default=1, help="Minimum reads required to keep a haplotype (default: 1)")
    parser.add_argument("--verbose", action="store_true", help="Show loading bar and append a summary at the bottom of the output file")
    parser.add_argument("--plot", action="store_true", help="Generate a karyotype-style heatmap PNG of read confidence")
    return parser.parse_args(args)

def print_progress_bar(iteration, total, length=40):
    """Call in a loop to create terminal progress bar"""
    if total == 0: return
    percent = ("{0:.1f}").format(100 * (iteration / float(total)))
    filled_length = int(length * iteration // total)
    bar = '█' * filled_length + '-' * (length - filled_length)
    sys.stdout.write(f'\rProgress: |{bar}| {percent}% Complete')
    sys.stdout.flush()
    if iteration == total: 
        print()

def create_confidence_plot(plot_data, plot_filename):
    """Draws a karyotype heatmap based on read counts."""
    try:
        import matplotlib.pyplot as plt
        import matplotlib.colors as mcolors
        import numpy as np
    except ImportError:
        print("\n[!] Warning: --plot requires 'matplotlib' and 'numpy'.")
        print("    Please install them using: pip install matplotlib numpy")
        return

    print(f"Generating confidence plot...")
    
    # Extract unique chromosomes in the order they appear
    chroms = list(dict.fromkeys(d['chrom'] for d in plot_data))
    
    # Determine read threshold for color scale 
    # (We use the 95th percentile so one massive read spike doesn't wash out the whole plot)
    reads = [d['reads'] for d in plot_data if d['reads'] > 0]
    max_reads = np.percentile(reads, 95) if reads else 1
    if max_reads == 0: max_reads = max(reads) if reads else 1

    # Setup figure size dynamically based on number of chromosomes
    fig, ax = plt.subplots(figsize=(12, max(4, len(chroms) * 0.8)))
    
    cmap = plt.get_cmap('Reds')
    norm = mcolors.Normalize(vmin=0, vmax=max_reads)
    
    for d in plot_data:
        y = chroms.index(d['chrom'])
        # Unsure / 0 reads gets colored light grey, others get mapped to the Red colormap
        if d['reads'] == 0:
            color = 'lightgrey'
        else:
            color = cmap(norm(d['reads']))
            
        # Draw a thick horizontal line for this genomic block
        ax.plot([d['start'], d['end']], [y, y], color=color, linewidth=14, solid_capstyle='butt')
        
    ax.set_yticks(range(len(chroms)))
    ax.set_yticklabels(chroms)
    ax.set_xlabel("Genomic Position (bp)")
    ax.set_title("Pangenome Imputation Confidence (Read Support)")
    ax.invert_yaxis() # Put chr1 at the top
    
    # Add a colorbar legend
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, orientation='vertical', fraction=0.046, pad=0.04)
    cbar.set_label('Supporting Reads (capped at 95th pct)')
    
    plt.tight_layout()
    plt.savefig(plot_filename, dpi=300)
    print(f"Confidence plot saved successfully to {plot_filename}")

def main(args=None):
    args = parse_args(args)

    # Auto-generate output filename if not provided
    if not args.output_bed:
        base, ext = os.path.splitext(args.imputed_bed)
        if args.imputed_bed.endswith(".h.bed"):
            base = args.imputed_bed[:-6]
            ext = ".h.bed"
        args.output_bed = f"{base}_masked{ext}"

    if args.verbose:
        print(f"Loading read evidence from {args.read_mapping}...")
        
    hapid_read_counts = {}

    # 1. Parse the read mapping file
    try:
        with open(args.read_mapping, 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith("#") or not line: continue
                parts = line.split()
                if len(parts) < 2: continue

                try:
                    count = int(parts[-1])
                except ValueError:
                    continue
                for hapid in parts[0].split(','):
                    hapid_read_counts[hapid] = hapid_read_counts.get(hapid, 0) + count
    except FileNotFoundError:
        print(f"Error: Could not find read mapping file at {args.read_mapping}")
        sys.exit(1)

    if args.verbose:
        print(f"Applying mask to {args.imputed_bed}...")
        
    masked_count = 0
    total_count = 0
    plot_data = [] # Stores data for the karyotype plot

    # 2. Process the BED file
    try:
        total_lines = sum(1 for _ in open(args.imputed_bed, 'r')) if args.verbose else 0

        with open(args.imputed_bed, 'r') as f_in, open(args.output_bed, 'w') as f_out:
            for i, line in enumerate(f_in, 1):
                if args.verbose: print_progress_bar(i, total_lines)

                if line.startswith("#"):
                    f_out.write(line)
                    continue

                columns = line.strip().split()
                if len(columns) < 10: continue
                    
                total_count += 1
                chrom = columns[0]
                start = int(columns[1])
                end = int(columns[2])
                checksum = columns[4]

                reads_supporting = hapid_read_counts.get(checksum, 0)
                
                # Save data for plotting
                if args.plot:
                    plot_data.append({'chrom': chrom, 'start': start, 'end': end, 'reads': reads_supporting})

                # Mask the data
                if reads_supporting < args.min_reads:
                    columns[4] = "."
                    columns[5] = "."
                    masked_count += 1

                f_out.write('\t'.join(columns) + '\n')
                
            if args.verbose and total_count > 0:
                f_out.write("\n# --- SUMMARY ---\n")
                f_out.write(f"# Total genomic blocks processed: {total_count}\n")
                f_out.write(f"# Blocks masked (< {args.min_reads} reads): {masked_count}\n")
                f_out.write(f"# Percentage masked: {(masked_count/total_count)*100:.2f}%\n")

    except FileNotFoundError:
        print(f"Error: Could not find imputed BED file at {args.imputed_bed}")
        sys.exit(1)

    if args.verbose:
        print(f"Done! Created {args.output_bed}")
        print(f"Masked {masked_count} out of {total_count} genomic blocks.")

    # 3. Generate Plot if requested
    if args.plot and plot_data:
        # Generate the PNG filename based on the output BED filename
        if args.output_bed.endswith(".h.bed"):
            plot_file = args.output_bed[:-6] + "_confidence.png"
        elif args.output_bed.endswith(".bed"):
            plot_file = args.output_bed[:-4] + "_confidence.png"
        else:
            plot_file = args.output_bed + "_confidence.png"
            
        create_confidence_plot(plot_data, plot_file)

if __name__ == "__main__":
    main()