# 🩺 MedLookUp

A snappy, single-file C++ Clinical Decision Support (CDS) sidekick for spotting drug-drug interactions before they cause trouble — powered by **raylib** and **raygui**.
> ⚠️ **Disclaimer:** MedLookUp is a personal/educational software project and is **not** intended for professional, clinical, or medical use. Always consult a qualified healthcare professional for medical advice or drug interaction decisions.


## 💊 What's Under the Hood

- **Custom Data Structures** (zero bloat, pure speed):
  - `PrefixTrie` (`O(L)` alphanumeric prefix autocomplete)
  - `DrugHashTable` (`O(1)` normalized drug name lookup)
  - `InteractionHashTable` (`O(1)` symmetric pairwise interaction lookup)
- **315 Medications & 871 Interactions**: Loaded straight from `medlookup_pharmacological_dataset.txt`.
- **Keyboard-First Workflow** (who needs a mouse anyway?):
  - `Tab` / `Shift+Tab`: Cycle focus between Drug Directory, Medication A, and Medication B
  - `Up` / `Down` + `Enter`: Navigate and pick from the directory or autocomplete dropdown
  - `Ctrl+S`: Swap Medication A and B
  - `Ctrl+L`: Clear all inputs
  - `Escape`: Dismiss active input/dropdown

## 🛠️ Build & Run

Grab `g++` (C++17) and `raylib`, then build and run with `make`:

```bash
make
make run
```

To clean build artifacts:

```bash
make clean
```

Or compile manually:

```bash
g++ -std=c++17 -O2 -Wall -Wextra main.cpp -lraylib -lGL -lm -lpthread -ldl -lrt -lX11 -o MedLookUp
./MedLookUp
```

## 🏥 Screenshots

<p align="center">
  <img src="assets/MedLookUp_Demo_1.png" alt="MedLookUp Demo 1" width="49%" />
  <img src="assets/MedLookUp_Demo_2.png" alt="MedLookUp Demo 2" width="49%" />
  <br />
  <img src="assets/MedLookUp_Demo_3.png" alt="MedLookUp Demo 3" width="99%" />
</p>

## ⚖️ License

This project is licensed under the [MIT License](LICENSE).

