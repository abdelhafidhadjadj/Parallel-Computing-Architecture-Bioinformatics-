# 🧬 Smith-Waterman Parallel Implementation

Parallel implementation of the Smith-Waterman algorithm for local protein sequence alignment.

**Author:** Hadjadj Abdelhafidh  
**Program:** Master 2 Bioinformatics  
**Institution:** USTHB (University of Science and Technology Houari Boumediene)  
**Year:** 2025-2026

---

## 📋 Table of Contents

- [Description](#description)
- [Features](#features)
- [Installation](#installation)
- [Usage](#usage)
- [Project Structure](#project-structure)
- [Dataset](#dataset)
- [Results](#results)
- [Technical Documentation](#technical-documentation)
- [License](#license)

---

## 📖 Description

This project implements the **Smith-Waterman algorithm** for local biological sequence alignment, with multiple parallelization strategies using Python's `multiprocessing` module.

The Smith-Waterman algorithm guarantees finding the optimal local alignment between two sequences, but its O(m×n) complexity makes it computationally expensive. This project explores how parallelization can improve performance for searching large protein databases.

---

## ✨ Features

### Implementations

- ✅ **Sequential** - Reference implementation
- ✅ **Pool.map()** - Simple parallelization with Pool
- ✅ **Pool.map_async()** - Asynchronous processing
- ✅ **Pool (chunked)** - Manual chunk control
- ✅ **Queue** - Producer-consumer pattern

### Analysis Tools

- 📊 **Profiling** - Identify bottlenecks
- 📈 **Benchmark** - Performance comparison
- 📉 **Scalability** - Scalability analysis
- 🎨 **Visualization** - Matplotlib graphs
- 🌐 **Web Interface** - Interactive Streamlit dashboard

### Dataset

- 🧬 **Real data** - Human proteins from UniProt
- 🎲 **Synthetic data** - Random generation
- 🔄 **FASTA conversion** - Standard format support

---

## 🚀 Installation

### Prerequisites
```bash
Python 3.+
pip (Python package manager)
```

### Installation Steps
```bash
# 1. Clone the project
git clone <repository-url>
cd projet_acp

# 2. Create virtual environment (recommended)
python -m venv venv
source venv/bin/activate  # Linux/Mac
# or
venv\Scripts\activate     # Windows

# 3. Install dependencies
pip install -r requirements.txt
```

### requirements.txt
```
matplotlib>=3.5.0
streamlit>=1.20.0
pandas>=1.5.0
numpy>=1.23.0
```

---

## 💻 Usage

### Command Line Interface
```bash
cd src
python main.py
```

**Main menu:**
```
1. Run sequential Smith-Waterman test
2. Run profiling analysis
3. Run comprehensive benchmark
4. Run scalability test
5. Generate synthetic database
6. Run all tests
7. Test with real protein data
8. Generate visualizations
9. Launch Streamlit Web Interface
0. Exit
```

### Streamlit Web Interface
```bash
cd src
streamlit run app_streamlit.py
```

The interface will open at `http://localhost:8501`

**Available pages:**
- 🏠 **Home** - Overview
- 🧪 **Quick Test** - Interactive quick test
- 📈 **Benchmark** - Complete results
- 📉 **Scalability** - Scalability analysis
- 📊 **Visualizations** - Graph gallery
- 📁 **Dataset Manager** - Data management
- ℹ️ **About** - Documentation

---

## 📁 Project Structure
```
projet_acp/
├── src/
│   ├── utils.py                          # Utility functions
│   ├── smith_waterman_sequential.py      # Sequential implementation
│   ├── smith_waterman_parallel_pool.py   # Pool parallelization
│   ├── smith_waterman_parallel_queue.py  # Queue parallelization
│   ├── profiling_analysis.py             # Profiling analysis
│   ├── benchmark.py                      # Performance tests
│   ├── visualize_results.py              # Graph generation
│   ├── main.py                           # CLI interface
│   └── app_streamlit.py                  # Web interface
├── data/
│   ├── blosum62.mat                      # Substitution matrix
│   ├── human_proteins_200.fasta          # FASTA dataset (to download)
│   └── real_proteins.txt                 # Converted dataset
├── results/
│   ├── benchmark_results.json            # Benchmark results
│   ├── scalability_results.json          # Scalability results
│   ├── profile_output.prof               # Profiling data
│   └── plots/                            # Generated graphs
├── tests/
│   └── test_smith_waterman.py            # Unit tests
├── docs/
│   └── DOCUMENTATION.md                  # Detailed documentation
├── README.md                             # This file
└── requirements.txt                      # Python dependencies
```

---

## 🧬 Dataset

### Download Real Data

Human proteins from **UniProt** (Swiss-Prot reviewed):
```bash
cd data

# Small dataset (200 proteins)
wget -O human_proteins_200.fasta \
"https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=organism_id:9606%20AND%20reviewed:true&size=200"

# Medium dataset (1000 proteins)
wget -O human_proteins_1000.fasta \
"https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=organism_id:9606%20AND%20reviewed:true&size=1000"
```

### Convert FASTA to Simple Format
```bash
cd src
python -c "from utils import convert_fasta_to_simple; convert_fasta_to_simple('../data/human_proteins_200.fasta', '../data/real_proteins.txt')"
```

---

## 📊 Results

### Typical Benchmark (2000 proteins, 4 cores)
```
Sequential:       18.76s  (baseline)
Parallel (2c):    12.08s  → Speedup: 1.55× (77.7% efficiency)
Parallel (4c):    10.07s  → Speedup: 1.86× (46.6% efficiency)
```

### Scalability
```
Cores    Speedup    Efficiency
  2      1.55×      77.7%
  4      1.86×      46.6%
  8      1.55×      19.4%
```

**Observation:** Optimal efficiency with 2-4 cores, degradation beyond due to overhead.

---

## 📚 Technical Documentation

### Smith-Waterman Algorithm

**Complexity:**
- Time: O(m × n)
- Space: O(m × n)

**Steps:**
1. Score matrix initialization
2. Dynamic programming fill
3. Traceback for alignment recovery

### Parallelization Strategies

**1. Pool.map()**
- Simplest
- Good for medium datasets
- Automatic distribution

**2. Pool.map_async()**
- Non-blocking
- Asynchronous retrieval
- Better for large databases

**3. Queue (Producer-Consumer)**
- Fine control
- Explicit management
- More complex

### Performance Metrics

**Speedup:**
```
S = T_sequential / T_parallel
```

**Efficiency:**
```
E = S / P × 100%
where P = number of processors
```

**Amdahl's Law:**
```
S_max = 1 / ((1-p) + p/n)
where p = parallelizable fraction
      n = number of processors
```

---

## 🎓 Academic Context

This project was developed as part of the **"Parallel Computing Architecture"** course in the Master 2 Bioinformatics program at USTHB.

**Course Information:**
- **Course:** Parallel Computing Architecture (PCA)
- **Level:** Master 2 Bioinformatics
- **Institution:** USTHB (University of Science and Technology Houari Boumediene)
- **Department:** Computer Science / Bioinformatics
- **Academic Year:** 2024-2025

**Learning Objectives:**
- Understand parallel computing architectures
- Master parallel programming in Python
- Analyze parallel algorithm performance
- Apply parallelization laws (Amdahl, Gustafson)
- Optimize bioinformatics algorithms

**Acquired Skills:**
- ✅ Parallelization with `multiprocessing`
- ✅ Performance analysis (profiling, benchmarking)
- ✅ Parallel scalability and efficiency
- ✅ Result visualization
- ✅ User interface development
- ✅ Real biological data management

**Applied Theoretical Concepts:**
- Amdahl's Law (parallelism limits)
- Gustafson's Law (scaled speedup)
- Data parallelism (SIMD)
- Communication overhead
- Load balancing

---

## 📄 License

Academic Project - USTHB 2025  
For educational and research purposes

---

## 👨‍💻 Author

**Hadjadj Abdelhafidh**  
Master 2 Bioinformatics  
USTHB, Algeria

---

## 🙏 Acknowledgments

- **USTHB** - Bioinformatics training
- **UniProt** - Quality protein data
- **Python Community** - Tools and libraries

---

## 📞 Contact

For any questions or suggestions about this project, feel free to contact me.

---

*Last updated: December 2025*