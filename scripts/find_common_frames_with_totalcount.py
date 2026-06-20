##### Python script that finds common Frame numbers across multiple .out files and reports their Residue ID #####

#!/usr/bin/env python3
"""
Finds total number of common frames across multiple .out files and exports their Frame numbers
Finds common frames across multiple .out files and exports their residue IDs
Run as python3 script.py 
Author: Arghya P. Ghosh
"""

import glob  # For finding files with wildcards
import os    # For handling file paths and directories

def read_file(filename):
    """
    Reads a .out file and extracts frame-residue pairs
    Args:
        filename (str): Path to .out file
    Returns:
        dict: {frame_number: residue_id} mapping
    """
    data = {}
    try:
        with open(filename, 'r') as f:
            # Skip the first line (header: "Frame Residue ID")
            next(f)  
            
            # Process each subsequent line
            for line in f:
                # Split line into columns using whitespace
                parts = line.strip().split()
                
                # Only process lines with at least 2 columns
                if len(parts) >= 2:
                    try:
                        # Convert first column to frame number (integer)
                        frame = int(parts[0])
                        # Convert second column to residue ID (integer)
                        residue = int(parts[1])
                        # Store in dictionary
                        data[frame] = residue
                    except (ValueError, IndexError):
                        # Skip lines with invalid numbers or formatting
                        continue
    except Exception as e:
        print(f"Error reading {filename}: {str(e)}")
    return data

def find_common_frames(all_data):
    """
    Identifies frames present in all files
    Args:
        all_data (list): List of dictionaries from read_file()
    Returns:
        list: Sorted list of common frame numbers
    """
    if not all_data:
        return []  # Return empty list if no data
    
    # Start with frames from first file
    common_frames = set(all_data[0].keys())
    
    # Narrow down to frames existing in all files
    for data in all_data[1:]:
        common_frames.intersection_update(data.keys())
    
    # Return sorted list of remaining common frames
    return sorted(common_frames)

def condense_frames(frames):
    """
    Converts a sorted list of frame numbers into a condensed range string
    Args:
        frames (list): Sorted list of integers
    Returns:
        str: Condensed frame range description (e.g., "1-3,5,7-9")
    """
    if not frames:
        return "None"
    
    condensed = []
    start = frames[0]
    end = start
    
    for frame in frames[1:]:
        if frame == end + 1:
            end = frame
        else:
            if start == end:
                condensed.append(str(start))
            else:
                condensed.append(f"{start}-{end}")
            start = frame
            end = frame
    
    # Add the last range
    if start == end:
        condensed.append(str(start))
    else:
        condensed.append(f"{start}-{end}")
    
    return ", ".join(condensed)

def main():
    """Main workflow controller"""
    # Output configuration
    output_filename = "common_frames_15printed.txt"
    
    # Find all .out files in current directory, sorted alphabetically
    files = sorted(glob.glob('*.out'))
    
    # Show diagnostic information
    print("\n=== Common Frame Analysis ===")
    print(f"Working directory: {os.getcwd()}")
    print(f"Found {len(files)} .out files:")
    for f in files:
        print(f" - {os.path.basename(f)}")
    
    # Read all files into list of dictionaries
    all_data = [read_file(f) for f in files]
    
    # Identify frames common to all files
    common_frames = find_common_frames(all_data)
    
    n = len(common_frames)

    first_5 = common_frames[:5]
    middle_5 = common_frames[n//2 - 2 : n//2 + 3]  # 5 elements centered at the middle
    last_5 = common_frames[-5:]

    # Generate condensed frame range description
    condensed_frames_str = condense_frames(common_frames)
    
    # Prepare output header with actual filenames
    header = ["Frame"] + [os.path.basename(f) for f in files]
    
    # Write results to file
    with open(output_filename, 'w') as outfile:
        # Write metadata
        outfile.write(f"# Total common frames: {len(common_frames)}\n")
        outfile.write(f"# Frames: {condensed_frames_str}\n")
        
        # Write header row
        outfile.write("\t".join(header) + "\n")
        
        # Write up to 5 common frames (or all if fewer than 5)
        for frame in first_5 + middle_5 + last_5:

        #for frame in common_frames[:5]:
            # Get residue IDs from all files for this frame
            residues = [str(data.get(frame, "N/A")) for data in all_data]
            # Format as tab-separated line
            outfile.write(f"{frame}\t" + "\t".join(residues) + "\n")
    
    # Final summary
    #print(f"\nFound {len(common_frames)} common frames: {condensed_frames_str}")
    print(f"Top 5 common frames written to: {output_filename}")
    print("Full path:", os.path.abspath(output_filename))

if __name__ == "__main__":
    # Execute only if run as a script
    main()
