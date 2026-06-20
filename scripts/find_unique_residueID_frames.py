"""
Residue Analysis Script
Purpose: Processes multiple .out files to find unique residue IDs and creates individual output files
Identifies top 5 residues by frame count
Author: Arghya P. Ghosh
Run script as : Python script.py
Make sure, all .out' file that generated from 'find_atom_id_multi_coords_parallel.py' script are all inside same directory.
Also includes frame numbers for each top residue

"""

import os
import glob

def convert_to_ranges(sorted_frames):
    """Convert sorted frame list to compact range notation"""
    if not sorted_frames:
        return []
    
    ranges = []
    start = sorted_frames[0]
    end = start
    
    for frame in sorted_frames[1:]:
        if frame == end + 1:
            end = frame
        else:
            ranges.append(f"{start}-{end}" if start != end else str(start))
            start = end = frame
            
    ranges.append(f"{start}-{end}" if start != end else str(start))
    return ranges

def collect_residue_data(filename):
    """Collects residue data with enhanced error handling"""
    residues = {}
    
    try:
        with open(filename, 'r') as file:
            # Skip header line
            next(file)
            
            for line_num, line in enumerate(file, 2):
                columns = line.strip().split()
                if len(columns) >= 2:
                    try:
                        frame = int(columns[0])
                        res_id = int(columns[1])
                        
                        if res_id not in residues:
                            residues[res_id] = {'count': 0, 'frames': []}
                        
                        residues[res_id]['count'] += 1
                        residues[res_id]['frames'].append(frame)
                    except (ValueError, IndexError):
                        continue
    
    except FileNotFoundError:
        print(f"❌ Error: File {filename} not found")
        return None, None
    except PermissionError:
        print(f"❌ Error: Permission denied for {filename}")
        return None, None
    except Exception as e:
        print(f"❌ Unexpected error with {filename}: {str(e)}")
        return None, None
    
    # Sort only if data was collected successfully
    if residues:
        sorted_residues = sorted(
            residues.items(),
            key=lambda x: (-x[1]['count'], x[0])
        )
        return residues, sorted_residues
    
    return {}, []

def process_files(file_pattern):
    """Process files with comprehensive error checking"""
    input_files = glob.glob(file_pattern)
    
    if not input_files:
        print(f"⚠️  No files found matching: {file_pattern}")
        return

    print(f"🔍 Processing {len(input_files)} files:")
    
    for input_file in input_files:
        base_name = os.path.basename(input_file)
        print(f"\nAnalyzing: {base_name}")
        
        # Get residue data with error checking
        residues, sorted_residues = collect_residue_data(input_file)
        
        # Skip processing if data collection failed
        if residues is None or sorted_residues is None:
            print(f"💥 Skipping {base_name} due to previous errors")
            continue
            
        output_file = (
            f"unique_ids_{base_name.replace('_matches', '')}"
            .replace('.out', '.txt')
            .lower()
        )
        
        try:
            with open(output_file, 'w') as f:
                f.write(f"Residue Analysis Report for {base_name}\n")
                f.write("=" * 50 + "\n\n")
                
                unique_ids = sorted(residues.keys())
                f.write(f"Total unique residues: {len(unique_ids)}\n")
                f.write(f"Unique IDs: {','.join(map(str, unique_ids))}\n\n")
                
                f.write("Top 5 Residues by Frame Occurrence:\n")
                for rank, (res_id, data) in enumerate(sorted_residues[:5], 1):
                    sorted_frames = sorted(data['frames'])
                    frame_ranges = convert_to_ranges(sorted_frames)
                    
                    f.write(f"{rank}. Residue {res_id} ({data['count']} frames)\n")
                    f.write(f"   Frames: {','.join(frame_ranges)}\n\n")
                
                # Additional statistics
                f.write("Summary Statistics:\n")
                if sorted_residues:
                    f.write(f"- Most frequent: Residue {sorted_residues[0][0]} ({sorted_residues[0][1]['count']} frames)\n")
                f.write(f"- Total frames analyzed: {sum(d['count'] for _, d in residues.items())}\n")
                
        except Exception as e:
            print(f"💥 Failed to write {output_file}: {str(e)}")

if __name__ == "__main__":
    FILE_PATTERN = "Watsite_*_matches.out"
    
    print("=== Robust Residue Analyzer ===")
    process_files(FILE_PATTERN)
    print("\n🎉 Processing completed. Check output files for results.")