import pandas as pd
import re

# Function to parse the file
def parse_cellosaurus(file_path, output_csv):
    data = []
    cell_id = None
    tissue = None
    
    with open(file_path, 'r', encoding='utf-8') as file:
        for line in file:
            line = line.strip()
            
            # Capture the cell ID from the AC field (considering multiple spaces)
            if line.startswith("AC"):  
                cell_id = re.split(r'\s{2,}', line)[1]  # Split by 2 or more spaces
            
            # Capture the tissue information after "In situ;"
            elif line.startswith("CC") and "Derived from site" in line:
                match = re.search(r"Derived from site: In situ; (.+?);", line)
                if match:
                    tissue = match.group(1)
            
            # End of entry
            elif line == "//":
                if cell_id:
                    data.append([cell_id, tissue if tissue else "Unknown"])  # Store even if tissue is missing
                cell_id = None
                tissue = None
    
    # Create DataFrame
    df = pd.DataFrame(data, columns=["Cell ID", "Tissue"])
    
    # Save DataFrame to CSV
    df.to_csv(output_csv, index=False, encoding='utf-8')
    
    return df

# Example usage
file_path = "../../00.Data/cellosaurus.txt"  # Change to your actual file path
output_csv = "../../00.Data/cellosaurus_parsed.csv"  # Change to your desired output file name
df = parse_cellosaurus(file_path, output_csv)
