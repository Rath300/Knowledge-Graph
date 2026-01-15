# Instructions for Cursor: BioBERT-Based Node Filtering and Path Generation

## Goal
Create functions to filter nodes by BioBERT embedding similarity across different thresholds and generate paths using similarity-driven DFS, matching the exact statistics shown in the reference tables.

## Step 1: Clone BioBERT Repository and Setup

```bash
# Clone the BioBERT repository
git clone https://github.com/dmis-lab/biobert.git
cd biobert

# Install required dependencies
pip install transformers torch pandas networkx numpy scipy
pip install sentencepiece  # May be needed for tokenization
```

## Step 2: Create Main Implementation File

Create a new Python file: `biobert_kg_filtering.py` with the following structure:

### Required Functions:

1. **`filter_nodes_by_threshold()`**
   - Input: kg_df (DataFrame), term (str), thresholds (list of floats)
   - Output: Dictionary with structure:
     ```
     {
         threshold: {
             'Disease': count,
             'Drugs': count,
             'Protein': count,
             'Anatomy': count,
             'Phenotype': count
         }
     }
     ```
   - Use BioBERT embeddings to calculate similarity
   - Filter nodes by the 5 categories: ['drug', 'gene/protein', 'anatomy', 'disease', 'effect/phenotype']
   - Map to display names: 'Drugs', 'Protein', 'Anatomy', 'Disease', 'Phenotype'

2. **`get_top_similar_nodes()`**
   - Input: kg_df, term, node_type, top_k
   - Output: List of tuples (node_name, similarity_score)
   - Returns top-k most similar nodes for a specific category
   - Should show examples like:
     - Disease: ['hypertension', 'hypertensive disorder'] with similarities [0.97043741, 0.96236253]
     - Drugs: 'uric acid' and its similar compound with similarity 0.66

3. **`generate_similarity_driven_paths()`**
   - Input: kg_df, seed_node_name, filtered_nodes_dict, max_depth, edge_types
   - Output: Dictionary with structure:
     ```
     {
         depth: {
             'total_paths': count,
             'unique_paths': count,
             'paths_with_duplicates': count  # where (x,y) and (y,x) exist with different sources
         }
     }
     ```
   - Use similarity-driven DFS (only explore nodes above similarity threshold)
   - Track path statistics by depth
   - Handle duplicate paths where (x,y) and (y,x) exist with different sources
   - Use 7 types of edges: ['indication', 'contraindication', 'drug_effect', 'disease_phenotype_positive', 'phenotype_phenotype', 'drug_drug', 'disease_disease']

4. **`filter_duplicate_paths()`**
   - Input: paths (list of path strings), kg_df
   - Output: filtered paths and duplicate statistics
   - Remove duplicates where x,y = y,x but sources are different
   - Example: Path from Drugbank (x,y) vs same path from Mondogroup (y,x)

## Step 3: Implementation Details

### BioBERT Model Loading:
```python
from transformers import AutoTokenizer, AutoModel
import torch

model_name = "dmis-lab/biobert-v1.1"  # or "emilyalsentzer/Bio_ClinicalBERT"
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModel.from_pretrained(model_name, use_safetensors=True)
model.eval()
```

### Node Type Mapping:
```python
NODE_TYPE_MAPPING = {
    'drug': 'Drugs',
    'gene/protein': 'Protein',
    'anatomy': 'Anatomy',
    'disease': 'Disease',
    'effect/phenotype': 'Phenotype'
}
```

### Threshold Analysis Function:
```python
def analyze_thresholds(kg_df, term, thresholds=[0.96, 0.9, 0.5, 0]):
    """
    Analyze node counts across different similarity thresholds.
    Returns table matching the format shown in the reference.
    """
    results = {}
    for threshold in thresholds:
        filtered = filter_nodes_by_threshold(kg_df, term, threshold)
        results[threshold] = {
            'Disease': len(filtered.get('disease', [])),
            'Drugs': len(filtered.get('drug', [])),
            'Protein': len(filtered.get('gene/protein', [])),
            'Anatomy': len(filtered.get('anatomy', [])),
            'Phenotype': len(filtered.get('effect/phenotype', []))
        }
    return results
```

### Path Generation with Statistics:
```python
def similarity_driven_dfs(kg_df, seed_node, filtered_nodes, max_depth=3):
    """
    Generate paths using similarity-driven DFS.
    Track statistics:
    - Total paths at each depth
    - Unique paths (without direction duplicates)
    - Paths with duplicate edges (x,y vs y,x from different sources)
    """
    paths_by_depth = {depth: [] for depth in range(1, max_depth + 1)}
    
    # DFS implementation that:
    # 1. Only explores nodes in filtered_nodes
    # 2. Tracks all paths by depth
    # 3. Records edge sources to detect duplicates
    
    return paths_by_depth
```

## Step 4: Expected Output Format

### Threshold Table Output:
```python
# Should match Table 1.1 format
thresholds = [0.96, 0.9, 0.5, 0]
results = analyze_thresholds(kg_df, "Hypertensive", thresholds)

# Print as table:
print("Thresholds/# of nodes | Disease | Drugs | Protein | Anatomy | Phenotype")
for thresh in thresholds:
    row = results[thresh]
    print(f"{thresh} | {row['Disease']} | {row['Drugs']} | {row['Protein']} | {row['Anatomy']} | {row['Phenotype']}")
```

### Path Statistics Output:
```python
# Should match Table 2.1 format
paths = generate_similarity_driven_paths(kg_df, "Hypertension", filtered_nodes, max_depth=3)

print("Depths | Number of unique paths (7 types of edges)")
for depth in [1, 2, 3]:
    stats = paths[depth]
    print(f"{depth} | {stats['total_paths']}({stats['unique_paths']}), un ({stats['deduplicated']})")
```

## Step 5: Specific Requirements

1. **Parallel Embeddings**: Generate embeddings for all 5 categories in parallel (separate lists per category)

2. **Similarity Calculation**: 
   - Use cosine similarity between term embedding and node embeddings
   - Calculate for each category separately
   - Sort descending by similarity

3. **Path Format**: 
   - Paths should be strings like: "node1 -> relation -> node2 -> relation -> node3"
   - Track edge sources to identify duplicates

4. **Deduplication Logic**:
   - Check if path (x,y) and (y,x) exist
   - Check if they have different sources
   - Count these as duplicates but keep both until deduplication step

5. **Performance**: 
   - Process nodes in batches for embeddings
   - Use caching for embeddings
   - Optimize DFS to avoid redundant computations

## Step 6: Test Cases

Test with:
- Term: "Hypertensive" → Should match Table 1.1 results
- Term: "Glaucoma" → Should match Table 1.1 (Glaucoma) results
- Path generation for "Hypertension" → Should match Table 2.1
- Path generation for "Glaucoma" → Should match Table 2.2

## Step 7: File Structure

```
biobert_kg_filtering/
├── biobert_kg_filtering.py  # Main implementation
├── requirements.txt         # Dependencies
├── test_examples.py        # Test cases
└── README.md               # Usage instructions
```

## Implementation Priority:

1. First: Node filtering by threshold (matches Table 1.1)
2. Second: Top-k similar nodes function (shows example nodes)
3. Third: Path generation with depth statistics (matches Table 2.1/2.2)
4. Fourth: Deduplication logic for paths

## Key Implementation Notes:

- Use BioBERT from Hugging Face (dmis-lab/biobert-v1.1)
- Filter nodes to the 5 allowed types before embedding
- Calculate embeddings in batches for performance
- Use NetworkX or custom DFS for path generation
- Track edge sources (x_source, y_source) for duplicate detection
- Match the exact output format shown in the reference tables




