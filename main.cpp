#include "raylib.h"
#define RAYGUI_IMPLEMENTATION
#include "raygui.h"

#include <chrono>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

// Core data structures representing a medication and a pairwise interaction.
// Represents a single medication entry loaded from the dataset.
struct DrugRecord {
    int id = -1;
    std::string name;
    std::string drugClass;
    std::string uses;
    std::string contraindications;
};

// Represents a pairwise interaction between two distinct drug IDs.
struct InteractionRecord {
    int id1 = -1;
    int id2 = -1;
    std::string severity;
    std::string description;
};

constexpr int MAX_DRUGS = 512;
constexpr int TABLE_BUCKETS = 127; // Prime bucket count to reduce hash collisions

// Prefix trie for fast autocomplete over alphanumeric drug names.
// Node in the PrefixTrie supporting 36 alphanumeric characters (a-z, 0-9).
struct TrieNode {
    TrieNode* children[36];
    bool isEnd;
    int drugId;

    TrieNode() : isEnd(false), drugId(-1) {
        for (int i = 0; i < 36; ++i) children[i] = nullptr;
    }
};

class PrefixTrie {
private:
    TrieNode* root;
    size_t memoryBytes;

    // Maps an ASCII character to a child index [0..35] (a-z -> 0..25, 0-9 -> 26..35).
    // Returns -1 for spaces, hyphens, and punctuation so they are ignored during lookup.
    int charIndex(char c) const {
        unsigned char uc = static_cast<unsigned char>(c);
        if (std::isalpha(uc)) return std::tolower(uc) - 'a';
        if (std::isdigit(uc)) return 26 + (uc - '0');
        return -1;
    }

    // Depth-first traversal from `node` that appends up to `maxResults` matching drug IDs to `outIds`.
    void collectDFS(TrieNode* node, int* outIds, int& count, int maxResults) const {
        if (!node || count >= maxResults) return;
        if (node->isEnd) {
            outIds[count++] = node->drugId;
        }
        for (int i = 0; i < 36 && count < maxResults; ++i) {
            if (node->children[i]) {
                collectDFS(node->children[i], outIds, count, maxResults);
            }
        }
    }

    // Recursively deallocates a trie subtree.
    void freeNode(TrieNode* node) {
        if (!node) return;
        for (int i = 0; i < 36; ++i) freeNode(node->children[i]);
        delete node;
    }

public:
    PrefixTrie() {
        root = new TrieNode();
        memoryBytes = sizeof(TrieNode);
    }
    PrefixTrie(const PrefixTrie&) = delete;
    PrefixTrie& operator=(const PrefixTrie&) = delete;
    ~PrefixTrie() { freeNode(root); }

    // Inserts `name` into the trie and associates its terminal node with `drugId`.
    // Non-alphanumeric characters are skipped; if an alphanumeric sequence already exists, the first drugId is kept.
    void insert(const std::string& name, int drugId) {
        TrieNode* curr = root;
        for (char c : name) {
            int idx = charIndex(c);
            if (idx < 0) continue; // Ignore spaces, hyphens, and punctuation so "Vitamin B-12" matches "vitamin b12".
            if (!curr->children[idx]) {
                curr->children[idx] = new TrieNode();
                memoryBytes += sizeof(TrieNode);
            }
            curr = curr->children[idx];
        }
        // Keep the first drug ID if two names normalize to the same alphanumeric sequence.
        if (!curr->isEnd) {
            curr->isEnd = true;
            curr->drugId = drugId;
        }
    }

    // Collects up to `maxResults` drug IDs whose normalized names start with `prefix`.
    // Returns 0 if `prefix` contains no alphanumeric characters or has no matching path.
    int autocomplete(const std::string& prefix, int* outIds, int maxResults) const {
        TrieNode* curr = root;
        bool hasAlnum = false;
        for (char c : prefix) {
            int idx = charIndex(c);
            if (idx < 0) continue;
            hasAlnum = true;
            if (!curr->children[idx]) return 0;
            curr = curr->children[idx];
        }
        if (!hasAlnum) return 0;
        int count = 0;
        collectDFS(curr, outIds, count, maxResults);
        return count;
    }

    size_t getMemoryBytes() const { return memoryBytes; }
};

// Separate-chaining hash table mapping normalized drug names to their IDs.
struct DrugHashNode {
    std::string key;
    int drugId;
    DrugHashNode* next;
};

class DrugHashTable {
private:
    DrugHashNode* buckets[TABLE_BUCKETS];
    size_t memoryBytes;

    // Returns a lowercase copy of `s` with all non-alphanumeric characters removed, matching PrefixTrie.
    std::string normalize(const std::string& s) const {
        std::string out;
        for (char c : s) {
            unsigned char uc = static_cast<unsigned char>(c);
            if (std::isalnum(uc))
                out += static_cast<char>(std::tolower(uc));
        }
        return out;
    }

    // Computes the bucket index for a normalized string using the djb2 hash algorithm.
    unsigned int hashFunc(const std::string& s) const {
        unsigned long hash = 5381; // djb2 string hash
        for (char c : s) hash = ((hash << 5) + hash) + static_cast<unsigned char>(c);
        return hash % TABLE_BUCKETS;
    }

public:
    DrugHashTable() : memoryBytes(sizeof(buckets)) {
        for (int i = 0; i < TABLE_BUCKETS; ++i) buckets[i] = nullptr;
    }

    DrugHashTable(const DrugHashTable&) = delete;
    DrugHashTable& operator=(const DrugHashTable&) = delete;
    ~DrugHashTable() {
        for (int i = 0; i < TABLE_BUCKETS; ++i) {
            DrugHashNode* curr = buckets[i];
            while (curr) {
                DrugHashNode* temp = curr;
                curr = curr->next;
                delete temp;
            }
        }
    }

    // Inserts or updates a drug name -> `drugId` mapping using its normalized form as the key.
    void insert(const std::string& name, int drugId) {
        std::string norm = normalize(name);
        unsigned int idx = hashFunc(norm);
        DrugHashNode* curr = buckets[idx];
        while (curr) {
            if (curr->key == norm) {
                curr->drugId = drugId;
                return;
            }
            curr = curr->next;
        }
        DrugHashNode* node = new DrugHashNode{norm, drugId, buckets[idx]};
        buckets[idx] = node;
        memoryBytes += sizeof(DrugHashNode) + norm.capacity();
    }

    // Looks up `name` (case- and whitespace-insensitive) and returns its drug ID, or -1 if not found.
    int find(const std::string& name) const {
        std::string norm = normalize(name);
        unsigned int idx = hashFunc(norm);
        DrugHashNode* curr = buckets[idx];
        while (curr) {
            if (curr->key == norm) return curr->drugId;
            curr = curr->next;
        }
        return -1;
    }

    size_t getMemoryBytes() const { return memoryBytes; }
};

// Separate-chaining hash table storing pairwise drug interactions keyed by sorted IDs.
struct InterHashNode {
    uint32_t pairKey;
    InteractionRecord record;
    InterHashNode* next;
};

class InteractionHashTable {
private:
    InterHashNode* buckets[TABLE_BUCKETS];
    size_t memoryBytes;

    // Packs two drug IDs into a symmetric 32-bit key (smaller ID in upper 16 bits, larger in lower 16 bits).
    uint32_t makePairKey(int idA, int idB) const {
        uint16_t lo = static_cast<uint16_t>(idA < idB ? idA : idB);
        uint16_t hi = static_cast<uint16_t>(idA < idB ? idB : idA);
        return (static_cast<uint32_t>(lo) << 16) | hi;
    }

public:
    InteractionHashTable() : memoryBytes(sizeof(buckets)) {
        for (int i = 0; i < TABLE_BUCKETS; ++i) buckets[i] = nullptr;
    }

    InteractionHashTable(const InteractionHashTable&) = delete;
    InteractionHashTable& operator=(const InteractionHashTable&) = delete;
    ~InteractionHashTable() {
        for (int i = 0; i < TABLE_BUCKETS; ++i) {
            InterHashNode* curr = buckets[i];
            while (curr) {
                InterHashNode* temp = curr;
                curr = curr->next;
                delete temp;
            }
        }
    }

    // Inserts or updates an interaction record keyed by the unordered pair (id1, id2).
    void insert(const InteractionRecord& rec) {
        uint32_t key = makePairKey(rec.id1, rec.id2);
        unsigned int idx = key % TABLE_BUCKETS;
        InterHashNode* curr = buckets[idx];
        while (curr) {
            if (curr->pairKey == key) {
                curr->record = rec;
                return;
            }
            curr = curr->next;
        }
        InterHashNode* node = new InterHashNode{key, rec, buckets[idx]};
        buckets[idx] = node;
        memoryBytes += sizeof(InterHashNode) + rec.severity.capacity() + rec.description.capacity();
    }

    // Looks up an interaction between `idA` and `idB`.
    // Returns nullptr if either ID is negative, both IDs are equal, or no interaction is recorded.
    const InteractionRecord* find(int idA, int idB) const {
        if (idA < 0 || idB < 0 || idA == idB) return nullptr;
        uint32_t key = makePairKey(idA, idB);
        unsigned int idx = key % TABLE_BUCKETS;
        InterHashNode* curr = buckets[idx];
        while (curr) {
            if (curr->pairKey == key) return &curr->record;
            curr = curr->next;
        }
        return nullptr;
    }

    size_t getMemoryBytes() const { return memoryBytes; }
};

// Loads drugs and interactions from the pipe-delimited dataset file into memory.
// Parses `filename` (pipe-delimited [DRUGS] and [INTERACTIONS] sections) and populates
// `drugs`, `trie`, `drugMap`, and `interMap`. Returns false if the file cannot be opened.
bool loadDataset(const std::string& filename, DrugRecord drugs[], int& drugCount,
                 int& interactionCount, PrefixTrie& trie, DrugHashTable& drugMap,
                 InteractionHashTable& interMap) {
    std::ifstream file(filename);
    if (!file.is_open()) return false;

    enum Section { NONE, DRUGS, INTERACTIONS } section = NONE;
    std::string line;
    drugCount = 0;
    interactionCount = 0;

    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back(); // Strip Windows CRLF line endings
        if (line.empty() || line[0] == '#') continue;

        if (line == "[DRUGS]") { section = DRUGS; continue; }
        if (line == "[INTERACTIONS]") { section = INTERACTIONS; continue; }

        std::string cols[5];
        int colIdx = 0;
        size_t start = 0;
        while (colIdx < 5) {
            size_t pos = line.find('|', start);
            if (pos == std::string::npos) {
                cols[colIdx++] = line.substr(start);
                break;
            }
            cols[colIdx++] = line.substr(start, pos - start);
            start = pos + 1;
        }

        if (section == DRUGS && colIdx == 5) {
            try {
                int id = std::stoi(cols[0]);
                if (id >= 0 && id < MAX_DRUGS && drugs[id].id == -1) {
                    drugs[id] = {id, cols[1], cols[2], cols[3], cols[4]};
                    trie.insert(cols[1], id);
                    drugMap.insert(cols[1], id);
                    drugCount++;
                }
            } catch (...) {}
        } else if (section == INTERACTIONS && colIdx == 4) {
            try {
                int id1 = std::stoi(cols[0]), id2 = std::stoi(cols[1]);
                if (id1 >= 0 && id1 < MAX_DRUGS && id2 >= 0 && id2 < MAX_DRUGS &&
                    id1 != id2 && drugs[id1].id != -1 && drugs[id2].id != -1) {
                    for (char& c : cols[2]) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                    interMap.insert({id1, id2, cols[2], cols[3]});
                    interactionCount++;
                }
            } catch (...) {}
        }
    }
    return true;
}

// Word-wraps text to fit within maxWidth pixels and returns the next available Y coordinate.
static Font appFont;
// Draws single-line text at (x, y) using the loaded application font.
static void drawTxt(const char* t, int x, int y, int sz, Color c) {
    DrawTextEx(appFont, t, {static_cast<float>(x), static_cast<float>(y)}, static_cast<float>(sz), 1.0f, c);
}
int DrawTextWrapped(const std::string& text, int x, int y, int maxWidth, int fontSize, Color color) {
    std::istringstream words(text);
    std::string word, line;
    int curY = y;
    while (words >> word) {
        std::string test = line.empty() ? word : line + " " + word;
        if (!line.empty() && MeasureTextEx(appFont, test.c_str(), static_cast<float>(fontSize), 1.0f).x > maxWidth) {
            drawTxt(line.c_str(), x, curY, fontSize, color);
            curY += fontSize + 5;
            line = word;
        } else {
            line = test;
        }
    }
    if (!line.empty()) {
        drawTxt(line.c_str(), x, curY, fontSize, color);
        curY += fontSize + 5;
    }
    return curY;
}

// Main application entry point: loads the dataset, initializes the window, and runs the UI loop.
int main() {
    DrugRecord drugs[MAX_DRUGS];
    int drugCount = 0, interactionCount = 0;
    PrefixTrie trie;
    DrugHashTable drugMap;
    InteractionHashTable interMap;

    bool loaded = loadDataset("medlookup_pharmacological_dataset.txt", drugs, drugCount, interactionCount, trie, drugMap, interMap);
    if (!loaded) {
        std::cerr << "ERROR: Could not open medlookup_pharmacological_dataset.txt in current directory!\n";
    }

    InitWindow(1200, 760, "MedLookUp // Clinical Decision Support");
    SetExitKey(KEY_NULL);
    SetTargetFPS(60);
    appFont = LoadFontEx("/usr/share/fonts/jetbrains-mono-fonts/JetBrainsMono-Regular.ttf", 32, nullptr, 0);
    if (appFont.texture.id == 0) appFont = GetFontDefault();
    else SetTextureFilter(appFont.texture, TEXTURE_FILTER_BILINEAR);
    GuiSetFont(appFont);

    // Light theme color palette
    Color bgLight = {245, 247, 250, 255}, cardWhite = {255, 255, 255, 255}, softGray = {241, 245, 249, 255};
    Color borderCol = {226, 232, 240, 255}, medBlue = {2, 132, 199, 255}, medTeal = {13, 148, 136, 255};
    Color emerald = {16, 185, 129, 255}, amber = {245, 158, 11, 255}, redAlert = {239, 68, 68, 255};
    Color textDark = {15, 23, 42, 255}, textMuted = {100, 116, 139, 255};

    // Apply light theme colors to raygui controls
    GuiSetStyle(DEFAULT, TEXT_SIZE, 15);
    GuiSetStyle(DEFAULT, BASE_COLOR_NORMAL, ColorToInt(cardWhite));
    GuiSetStyle(DEFAULT, BASE_COLOR_FOCUSED, ColorToInt({224, 242, 254, 255}));
    GuiSetStyle(DEFAULT, BASE_COLOR_PRESSED, ColorToInt({186, 230, 253, 255}));
    GuiSetStyle(DEFAULT, TEXT_COLOR_NORMAL, ColorToInt(textDark));
    GuiSetStyle(DEFAULT, TEXT_COLOR_FOCUSED, ColorToInt(medBlue));
    GuiSetStyle(DEFAULT, BORDER_COLOR_NORMAL, ColorToInt(borderCol));
    GuiSetStyle(DEFAULT, BORDER_COLOR_FOCUSED, ColorToInt(medBlue));

    constexpr int INPUT_BUF = 128;
    char inputA[INPUT_BUF] = "", inputB[INPUT_BUF] = "", prevInputA[INPUT_BUF] = "", prevInputB[INPUT_BUF] = "";
    char dirFilter[INPUT_BUF] = "", prevFilter[INPUT_BUF] = "\x01";
    bool editA = false, editB = false, editDir = true;
    int selectedIdA = -1, selectedIdB = -1, activeSlot = 0, suggIdxA = 0, suggIdxB = 0, dirCursor = 0;
    int filteredIds[MAX_DRUGS], fCount = 0;
    double queryUs = 0.0;
    size_t indexBytes = trie.getMemoryBytes() + drugMap.getMemoryBytes() + interMap.getMemoryBytes();
    Vector2 dirScroll = {0, 0};

    while (!WindowShouldClose()) {
        // Cycle keyboard focus between Directory, Slot A, and Slot B with Tab/Shift+Tab
        if (IsKeyPressed(KEY_TAB)) {
            bool shift = IsKeyDown(KEY_LEFT_SHIFT) || IsKeyDown(KEY_RIGHT_SHIFT);
            int cur = editDir ? 0 : (editA ? 1 : (editB ? 2 : 0));
            int nxt = (cur + (shift ? 2 : 1)) % 3;
            editDir = (nxt == 0); editA = (nxt == 1); editB = (nxt == 2);
            if (editA) activeSlot = 0; else if (editB) activeSlot = 1;
        }
        if (IsKeyPressed(KEY_ESCAPE)) { editA = editB = editDir = false; }
        bool ctrl = IsKeyDown(KEY_LEFT_CONTROL) || IsKeyDown(KEY_RIGHT_CONTROL);
        if (ctrl && IsKeyPressed(KEY_S)) {
            std::swap(selectedIdA, selectedIdB);
            char tmp[INPUT_BUF]; std::strcpy(tmp, inputA); std::strcpy(inputA, inputB); std::strcpy(inputB, tmp);
            editA = editB = false; suggIdxA = suggIdxB = 0;
        }
        if (ctrl && IsKeyPressed(KEY_L)) {
            inputA[0] = inputB[0] = '\0'; selectedIdA = selectedIdB = -1; editA = editB = false;
        }

        // Recompute autocomplete suggestions and interaction lookup each frame
        int suggA[5], suggB[5], countA = 0, countB = 0;
        auto t0 = std::chrono::high_resolution_clock::now();
        if (editA && std::strlen(inputA) > 0) countA = trie.autocomplete(inputA, suggA, 5);
        if (editB && std::strlen(inputB) > 0) countB = trie.autocomplete(inputB, suggB, 5);
        if (suggIdxA >= countA) suggIdxA = 0;
        if (suggIdxB >= countB) suggIdxB = 0;

        if (editA && countA > 0) {
            if (IsKeyPressed(KEY_DOWN)) suggIdxA = (suggIdxA + 1) % countA;
            if (IsKeyPressed(KEY_UP)) suggIdxA = (suggIdxA - 1 + countA) % countA;
            if (IsKeyPressed(KEY_ENTER)) {
                selectedIdA = suggA[suggIdxA]; std::strncpy(inputA, drugs[selectedIdA].name.c_str(), INPUT_BUF - 1); inputA[INPUT_BUF - 1] = '\0'; editA = false;
            }
        } else if (editB && countB > 0) {
            if (IsKeyPressed(KEY_DOWN)) suggIdxB = (suggIdxB + 1) % countB;
            if (IsKeyPressed(KEY_UP)) suggIdxB = (suggIdxB - 1 + countB) % countB;
            if (IsKeyPressed(KEY_ENTER)) {
                selectedIdB = suggB[suggIdxB]; std::strncpy(inputB, drugs[selectedIdB].name.c_str(), INPUT_BUF - 1); inputB[INPUT_BUF - 1] = '\0'; editB = false;
            }
        }

        int exactA = drugMap.find(inputA), exactB = drugMap.find(inputB);
        selectedIdA = (exactA != -1) ? exactA : -1;
        selectedIdB = (exactB != -1) ? exactB : -1;
        const InteractionRecord* interaction = interMap.find(selectedIdA, selectedIdB);
        auto t1 = std::chrono::high_resolution_clock::now();
        if (std::strcmp(inputA, prevInputA) != 0 || std::strcmp(inputB, prevInputB) != 0) {
            std::strcpy(prevInputA, inputA); std::strcpy(prevInputB, inputB);
            queryUs = std::chrono::duration<double, std::micro>(t1 - t0).count();
        }
        BeginDrawing();
        ClearBackground(bgLight);

        // Top navigation bar with app title, live stats, and Clear All button
        DrawRectangle(0, 0, 1200, 56, cardWhite);
        DrawLine(0, 56, 1200, 56, borderCol);
        DrawRectangleRounded({20, 13, 30, 30}, 0.3f, 6, medBlue);
        DrawRectangle(32, 19, 6, 18, cardWhite);
        DrawRectangle(26, 25, 18, 6, cardWhite);
        drawTxt("MedLookUp", 60, 17, 22, textDark);
        drawTxt("Clinical Interaction Dashboard", 185, 22, 14, textMuted);
        drawTxt(TextFormat("%d Drugs | %d Interactions | RAM: %.1f KB | Lookup: %.2f us",
                drugCount, interactionCount, indexBytes / 1024.0, queryUs), 510, 21, 13, textMuted);

        if (GuiButton({1070, 13, 110, 30}, "Clear All")) {
            inputA[0] = inputB[0] = '\0';
            selectedIdA = selectedIdB = -1;
            editA = editB = false;
        }

        if (!loaded) {
            drawTxt("FATAL: medlookup_pharmacological_dataset.txt not found!", 40, 100, 20, redAlert);
            EndDrawing();
            continue;
        }

        // Left sidebar: searchable drug directory
        DrawRectangleRounded({20, 74, 260, 666}, 0.03f, 8, cardWhite);
        DrawRectangleRoundedLinesEx({20, 74, 260, 666}, 0.03f, 8, 1.0f, borderCol);
        drawTxt("DRUG DIRECTORY", 34, 88, 12, textMuted);
        drawTxt(activeSlot == 0 ? "Assigning: Slot A" : "Assigning: Slot B", 168, 88, 12, activeSlot == 0 ? medBlue : medTeal);
        if (GuiTextBox({32, 108, 236, 32}, dirFilter, INPUT_BUF, editDir)) {
            editDir = !editDir;
            if (editDir) { editA = false; editB = false; }
        }

        if (std::strcmp(dirFilter, prevFilter) != 0) {
            std::strcpy(prevFilter, dirFilter);
            fCount = 0; dirCursor = 0; dirScroll.y = 0;
            std::string fStr(dirFilter);
            for (char& c : fStr) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
            for (int i = 0; i < MAX_DRUGS; ++i) {
                if (drugs[i].id < 0) continue;
                std::string nm = drugs[i].name;
                for (char& c : nm) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
                if (fStr.empty() || nm.find(fStr) != std::string::npos) filteredIds[fCount++] = i;
            }
        }
        if (editDir && fCount > 0) {
            if (IsKeyPressed(KEY_DOWN)) dirCursor = (dirCursor + 1) % fCount;
            if (IsKeyPressed(KEY_UP)) dirCursor = (dirCursor - 1 + fCount) % fCount;
            float targetY = dirCursor * 32.0f;
            if (targetY + dirScroll.y < 0) dirScroll.y = -targetY;
            if (targetY + dirScroll.y > 540.0f) dirScroll.y = 540.0f - targetY;
            if (IsKeyPressed(KEY_ENTER)) {
                int id = filteredIds[dirCursor];
                if (activeSlot == 0) {
                    selectedIdA = id; std::strncpy(inputA, drugs[id].name.c_str(), INPUT_BUF - 1); inputA[INPUT_BUF - 1] = '\0'; activeSlot = 1;
                } else {
                    selectedIdB = id; std::strncpy(inputB, drugs[id].name.c_str(), INPUT_BUF - 1); inputB[INPUT_BUF - 1] = '\0'; activeSlot = 0;
                }
            }
        }

        Rectangle view = {0, 0, 0, 0};
        Rectangle listBounds = {32, 148, 236, 580};
        Rectangle contentRec = {0, 0, 220, fCount * 32.0f};
        GuiScrollPanel(listBounds, nullptr, contentRec, &dirScroll, &view);
        BeginScissorMode(static_cast<int>(view.x), static_cast<int>(view.y), static_cast<int>(view.width), static_cast<int>(view.height));
        bool inView = CheckCollisionPointRec(GetMousePosition(), view);
        for (int i = 0; i < fCount; ++i) {
            int id = filteredIds[i];
            float iy = view.y + dirScroll.y + i * 32.0f;
            if (iy + 30 < view.y || iy > view.y + view.height) continue;
            Rectangle row = {view.x + 2, iy, view.width - 14, 28};
            if (!inView) GuiLock();
            bool clicked = GuiButton(row, drugs[id].name.c_str());
            if (!inView) GuiUnlock();
            if (clicked) {
                if (activeSlot == 0) {
                    selectedIdA = id; std::strncpy(inputA, drugs[id].name.c_str(), INPUT_BUF - 1); inputA[INPUT_BUF - 1] = '\0'; activeSlot = 1;
                } else {
                    selectedIdB = id; std::strncpy(inputB, drugs[id].name.c_str(), INPUT_BUF - 1); inputB[INPUT_BUF - 1] = '\0'; activeSlot = 0;
                }
            }
            if (id == selectedIdA) DrawRectangleRoundedLinesEx(row, 0.2f, 4, 1.5f, medBlue);
            else if (id == selectedIdB) DrawRectangleRoundedLinesEx(row, 0.2f, 4, 1.5f, medTeal);
            if (editDir && i == dirCursor) DrawRectangleRoundedLinesEx(row, 0.2f, 4, 1.5f, textDark);
        }
        EndScissorMode();
        // Right panel: Medication A/B search bars, swap button, and detail cards
        drawTxt("MEDICATION A", 300, 76, 12, medBlue);
        if (GuiTextBox({300, 94, 410, 36}, inputA, INPUT_BUF, editA) && !(countA > 0 && CheckCollisionPointRec(GetMousePosition(), {300, 132, 410, countA * 30.0f}))) {
            editA = !editA; if (editA) { editB = false; editDir = false; } activeSlot = 0;
        }
        if (GuiButton({720, 94, 40, 36}, "<->")) {
            std::swap(selectedIdA, selectedIdB);
            char tmp[INPUT_BUF]; std::strcpy(tmp, inputA); std::strcpy(inputA, inputB); std::strcpy(inputB, tmp);
            editA = editB = false; suggIdxA = suggIdxB = 0;
        }
        drawTxt("MEDICATION B", 770, 76, 12, medTeal);
        if (GuiTextBox({770, 94, 410, 36}, inputB, INPUT_BUF, editB) && !(countB > 0 && CheckCollisionPointRec(GetMousePosition(), {770, 132, 410, countB * 30.0f}))) {
            editB = !editB; if (editB) { editA = false; editDir = false; } activeSlot = 1;
        }
        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) {
            Vector2 mp = GetMousePosition();
            if (editA && !CheckCollisionPointRec(mp, {300, 94, 410, 36 + countA * 30.0f})) editA = false;
            if (editB && !CheckCollisionPointRec(mp, {770, 94, 410, 36 + countB * 30.0f})) editB = false;
            if (editDir && !CheckCollisionPointRec(mp, {20, 74, 260, 666})) editDir = false;
        }

        // Renders a medication detail card at (x, y) showing its name, class badge, uses, and contraindications.
        auto drawCard = [&](int x, int y, int drugId, Color accent, const char* slotLabel) {
            Rectangle rec = {static_cast<float>(x), static_cast<float>(y), 430, 330};
            DrawRectangleRounded(rec, 0.04f, 8, cardWhite);
            DrawRectangleRoundedLinesEx(rec, 0.04f, 8, 1.5f, (drugId >= 0) ? accent : borderCol);
            if (drugId >= 0) {
                const DrugRecord& d = drugs[drugId];
                drawTxt(d.name.c_str(), x + 20, y + 18, 22, textDark);
                int cw = static_cast<int>(MeasureTextEx(appFont, d.drugClass.c_str(), 12.0f, 1.0f).x) + 20;
                DrawRectangleRounded({static_cast<float>(x + 20), static_cast<float>(y + 48), static_cast<float>(cw), 22}, 0.5f, 6, softGray);
                drawTxt(d.drugClass.c_str(), x + 30, y + 53, 12, accent);
                DrawLine(x + 20, y + 82, x + 410, y + 82, borderCol);
                drawTxt("THERAPEUTIC USES", x + 20, y + 94, 11, textMuted);
                BeginScissorMode(x + 16, y + 110, 398, 175);
                int nextY = DrawTextWrapped(d.uses, x + 20, y + 112, 390, 15, textDark) + 12;
                EndScissorMode();
                if (nextY < y + 295) {
                    drawTxt("CONTRAINDICATIONS", x + 20, nextY, 11, redAlert);
                    BeginScissorMode(x + 16, nextY + 16, 398, (y + 320) - (nextY + 16));
                    DrawTextWrapped(d.contraindications, x + 20, nextY + 18, 390, 15, textMuted);
                    EndScissorMode();
                }
            } else {
                drawTxt(slotLabel, x + 125, y + 155, 15, textMuted);
            }
        };
        drawCard(300, 146, selectedIdA, medBlue, "Select Medication A");
        drawCard(750, 146, selectedIdB, medTeal, "Select Medication B");

        for (int i = 0; i < countA; ++i) {
            Rectangle item = {300, 132.0f + i * 30.0f, 410, 28};
            if (GuiButton(item, drugs[suggA[i]].name.c_str())) {
                std::strncpy(inputA, drugs[suggA[i]].name.c_str(), INPUT_BUF - 1); inputA[INPUT_BUF - 1] = '\0';
                selectedIdA = suggA[i]; editA = false;
            }
            if (i == suggIdxA) DrawRectangleRoundedLinesEx(item, 0.2f, 4, 2.0f, medBlue);
        }
        for (int i = 0; i < countB; ++i) {
            Rectangle item = {770, 132.0f + i * 30.0f, 410, 28};
            if (GuiButton(item, drugs[suggB[i]].name.c_str())) {
                std::strncpy(inputB, drugs[suggB[i]].name.c_str(), INPUT_BUF - 1); inputB[INPUT_BUF - 1] = '\0';
                selectedIdB = suggB[i]; editB = false;
            }
            if (i == suggIdxB) DrawRectangleRoundedLinesEx(item, 0.2f, 4, 2.0f, medTeal);
        }

        // Bottom panel: interaction severity meter and clinical description
        int sevLevel = 0; // 0 = none/clear, 1 = minor, 2 = moderate, 3 = major
        Color sevCol = borderCol;
        if (selectedIdA >= 0 && selectedIdB >= 0) {
            if (selectedIdA == selectedIdB) { sevLevel = 2; sevCol = amber; }
            else if (interaction) {
                sevLevel = (interaction->severity == "MAJOR") ? 3 : (interaction->severity == "MODERATE") ? 2 : 1;
                sevCol = (sevLevel == 3) ? redAlert : (sevLevel == 2) ? amber : medBlue;
            } else { sevLevel = 1; sevCol = emerald; }
        }

        DrawRectangleRounded({300, 494, 880, 246}, 0.03f, 8, cardWhite);
        DrawRectangleRoundedLinesEx({300, 494, 880, 246}, 0.03f, 8, 1.5f, sevCol);
        drawTxt("INTERACTION SEVERITY METER", 322, 512, 12, textMuted);

        const char* labels[4] = {"NONE / CLEAR", "MINOR", "MODERATE", "MAJOR"};
        Color segCols[4] = {emerald, medBlue, amber, redAlert};
        bool isDuplicate = (selectedIdA >= 0 && selectedIdA == selectedIdB);
        for (int s = 0; s < 4; ++s) {
            bool active = false;
            if (selectedIdA >= 0 && selectedIdB >= 0) {
                if (isDuplicate) active = (s == 2);
                else if (!interaction) active = (s == 0);
                else active = (s == 1 && interaction->severity == "MINOR") ||
                              (s == 2 && interaction->severity == "MODERATE") ||
                              (s == 3 && interaction->severity == "MAJOR");
            }
            Rectangle seg = {322.0f + s * 210.0f, 534, 198, 28};
            DrawRectangleRounded(seg, 0.35f, 6, active ? segCols[s] : softGray);
            drawTxt(labels[s], static_cast<int>(seg.x + 14), 542, 12, active ? cardWhite : textMuted);
        }

        if (selectedIdA >= 0 && selectedIdB >= 0) {
            if (selectedIdA == selectedIdB) {
                drawTxt("Identical medication selected in both slots.", 322, 584, 18, amber);
            } else if (interaction) {
                drawTxt(TextFormat("%s  +  %s  (%s)", drugs[selectedIdA].name.c_str(), drugs[selectedIdB].name.c_str(), interaction->severity.c_str()), 322, 582, 20, sevCol);
                BeginScissorMode(318, 614, 844, 118);
                DrawTextWrapped(interaction->description, 322, 616, 836, 16, textDark);
                EndScissorMode();
            } else {
                drawTxt(TextFormat("No known interaction between %s and %s.", drugs[selectedIdA].name.c_str(), drugs[selectedIdB].name.c_str()), 322, 592, 18, emerald);
            }
        } else {
            drawTxt("Select Medication A and Medication B from the directory or search bars.", 322, 592, 16, textMuted);
        }
        EndDrawing();
    }

    if (appFont.texture.id != GetFontDefault().texture.id) UnloadFont(appFont);
    CloseWindow();
    return 0;
}

/*
⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠙⣶⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⣿⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⠕⢤⣀⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣳⠀⣄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢹⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣼⣿⣿⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠸⡆⢹⡄⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡄⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣠⣿⣿⣿⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⣶⣀⣳⡀⣹⡀⠈⡆⠀⠀⠀⠀⠀⠸⠀⠀⠀⠀⠀⠀⠀⢰⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠔⠚⢻⣿⣿⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢿⠀⠀⣆⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢹⠉⠙⢛⠓⠻⡵⣾⣤⣀⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀⠀⣆⡀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠔⠋⣇⠀⠀⠈⢿⣿⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⢸⣇⠀⣹⣤⡴⢟⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠸⠠⠀⠀⢣⠀⠐⡀⢧⠈⠑⠢⢄⡀⢰⠀⠀⠀⠀⠀⠀⠀⢋⠀⠀⡀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠆⠀⠘⡄⠀⠀⠸⣿⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡇⢨⢾⡾⠽⢫⠀⠈⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢠⠀⠀⠱⡀⠘⡌⠷⣄⠀⠀⠉⢺⠀⠀⠀⠀⠀⠀⠀⢸⢨⡏⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠸⡀⠀⠱⡀⡀⠀⠹⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣷⣿⠚⢱⠀⠀⢣⠀⠸⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠃⠀⠀⢑⣀⠈⠢⠘⢆⠀⠀⠘⡆⠀⠀⠀⠀⠀⠀⠠⠀⠑⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢣⠀⠀⢣⠡⠀⠀⢹⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⡾⢫⠀⠀⠹⣣⠀⠀⠣⡀⠙⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣴⣿⣿⣿⣿⣿⣿⣿⣷⣼⢧⡀⠀⠃⠀⠀⠀⠀⠀⠀⠀⡆⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⢇⠀⠈⢣⠢⡀⢹⠀⠀⠀⠀⠀⠀⠀⠀⠀⣠⠋⠀⠀⠀⠀⠀⠑⣀⣄⣤⣐⢄⠘⢆⠀⠀⢠⠀⠀⠀⠀⢀⠀⠀⠀⢹⣿⣿⣿⣿⣿⣿⣿⣿⢿⣯⣟⣆⡆⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⢤⠃⠀⣣⠿⢼⠀⠀⠀⠀⠀⠀⠀⠀⢠⠇⠀⠀⠸⠀⢀⣠⣼⣿⣿⣿⣿⣿⡀⠀⢇⡀⠸⠀⠀⠀⠀⠇⠀⠀⠀⢸⣿⣿⡿⡟⢿⡿⠃⠀⠀⢿⣧⣿⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠉⠒⢧⢀⢸⠀⠀⠸⠀⠀⠀⠀⠀⠂⢨⠀⡀⢀⣰⣾⣿⣿⣿⣿⣿⣿⣷⠀⠀⠀⡇⢄⠀⠀⠀⡘⠀⠀⠀⠀⠀⣿⠹⣷⡹⢎⣷⡦⢤⡤⣼⠟⠀⡇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠢⡀⠀⠀⠀⠀⠀⠀⡰⠁⠸⠀⠀⠘⡀⠀⢠⠀⠀⠀⠘⠀⡆⣸⡿⣿⣿⣿⣿⣿⣿⠋⠉⠀⠀⠀⠁⢸⠀⠀⡐⠁⠀⠀⠀⠀⠀⠘⢧⣈⡛⢻⣭⡧⠞⠉⠁⠀⢀⡇⠀⠀⠀⠀⠀⠀⠀⠃⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠑⡄⠀⠀⠀⠀⢠⠃⠀⢰⡅⢸⠀⡇⠀⠸⡄⠀⠀⢸⡇⣷⣿⡇⢿⡿⣿⢏⣶⡹⣶⡶⡶⠀⠀⠀⠀⢃⠤⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣀⣼⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣾⡇
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⢆⠀⠀⢀⠌⠀⠀⢸⡄⠘⡄⢃⠀⠀⡇⠀⠀⠘⣰⡿⡿⣧⡘⢧⡙⠿⠷⣿⠫⠖⠛⠀⠀⠀⠠⠊⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣰⠋⣼⠀⢸⠀⠀⠀⠀⠀⠀⡀⠀⢰⣿⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⢳⡆⢹⡀⠆⠀⠸⣦⡀⣇⠸⠀⠀⣿⠀⠀⠀⡄⣷⣡⠀⠉⠙⠛⠚⠋⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠁⠀⡇⠀⡘⠀⠀⠀⠀⠀⠀⡇⢀⠞⠁⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡳⡌⣷⡘⡀⠀⢹⡀⢿⠀⢇⠀⢹⡆⠀⠀⢧⢿⣷⣵⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣸⠃⠀⡅⠀⠀⠀⠀⡄⠀⡏⠁⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣡⠘⣿⣷⡈⠀⠚⡇⢸⠀⢸⡀⢸⣷⠀⠀⢸⢸⣻⣿⣞⠂⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣰⣿⠀⢀⡇⠀⠀⠀⠀⡇⠀⠂⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡠⢴⠊⠈⢆⠘⡝⣷⣦⡀⢣⠸⣤⠸⡇⢸⣿⠀⠀⠘⡰⣿⣿⠈⣦⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⣾⠟⡧⠀⢸⡁⠀⠀⠀⠀⡇⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⣅⣀⡷⠔⠊⠑⡿⢉⣀⠀⢺⠠⠼⡇⡇⢸⣿⠂⠀⠀⠱⣷⣿⡇⣸⣷⣄⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⡴⡋⢈⢹⠇⠀⢸⠀⠀⠀⠀⠀⠇⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠁⠀⠀⠀⠀⠣⡐⣂⠐⠀⠱⡀⣇⡆⠀⢻⣶⠀⠀⠀⢿⣿⡿⢻⡿⠋⠙⢢⣄⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠴⢹⠃⠗⢀⢸⠀⠀⢸⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠑⡄⠉⣀⠀⠑⣄⢣⠀⠘⣿⠀⠀⠀⢼⣷⢻⢸⡇⠀⣀⣉⣦⣭⣳⣶⣤⣄⣀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣠⠖⠁⠀⣼⠸⠁⡈⣼⠀⠀⢸⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⢆⠠⠌⠐⠈⢿⠀⠀⣿⡇⠀⠀⢺⣿⣿⢾⣧⠞⢻⡏⠀⠀⠀⠀⢸⠀⠈⠉⠒⠠⠤⢀⣀⣀⣀⡴⠊⠀⠀⡄⠀⡿⠀⡀⢰⡟⠀⠀⢸⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢳⡐⢋⣡⡾⣦⡀⢻⣿⠀⠀⣿⣿⡿⠋⠁⠀⡻⠀⢠⣶⣲⣦⣼⠁⠀⠀⠀⠀⠀⠀⠀⠈⠀⠀⠀⠀⠀⠐⠸⡷⢦⣇⢸⡇⠀⠀⢨⠀⠀⠀⡤⠀⠀⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⠉⠀⠀⢅⠈⠛⡽⣿⡿⠃⠛⣾⢿⡆⠀⢿⠏⠀⠀⠀⠀⣷⠀⣾⣿⣯⠟⠁⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠐⣇⠀⠈⠹⡇⠀⠀⢸⠀⠀⠀⣧⠀⢰⠀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡠⠒⠉⠀⠀⠀⠀⠀⠁⠀⠘⣆⠀⠀⠀⠘⢿⡇⠀⢸⠀⠀⠀⠀⠀⢻⠉⠻⣷⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⢿⣷⡄⠀⣹⠀⢣⢸⡇⠀⠀⣷⠀⢘⡀⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠎⠀⠀⠀⠀⠀⠀⠀⠀⠀⠐⢏⡉⢧⡀⠀⠀⠈⢳⠀⢸⠂⠀⠀⠀⠀⢸⡀⠀⠹⣿⣄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⣿⣷⠀⣧⠀⢸⡸⡇⠀⠀⡷⡀⠀⡇⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡎⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠹⠙⡻⣆⠀⠀⠈⢣⡈⠀⠀⠀⠀⠀⠀⡇⠀⠀⠈⢿⣦⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢹⣿⠦⣽⠀⢸⢻⣧⠀⠀⣏⡇⢠⠇⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠖⠁⠘⢆⠀⠀⠀⠹⠂⣉⠀⠀⠀⠀⢹⠀⠀⠀⠈⠻⣷⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢘⣿⡀⢞⠀⢸⡈⢿⠀⠀⡇⣷⠀⡇⢸⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢀⠃⠀⠀⡰⠋⢳⡠⠂⠀⠀⣾⠽⠖⢲⣤⢬⡇⠀⠀⠀⠀⠙⢿⣆⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⣿⡇⢸⠀⢸⠀⢸⠀⢠⣧⣹⡄⢣⠀⡇⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢠⠃⠀⠀⢰⢡⡔⠁⠀⠀⠀⡜⠀⠀⣴⠉⠀⡄⣧⠀⠀⠀⠀⠀⠀⢻⣷⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⡇⢸⠀⢸⠀⢸⠀⢸⣿⣿⣷⠈⠀⢸⠀⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠀⠀⡠⠊⠁⠀⠀⢀⡠⠊⣠⢴⠻⡅⢠⣡⠖⠻⡀⠀⠀⠀⠀⠀⠀⠙⣿⣄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢸⣿⡱⠀⡆⠀⢰⠀⢸⠻⣿⣿⡆⠀⠘⡆⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡎⠀⠀⠀⢀⠴⢡⠖⠙⡿⡄⠦⡙⠎⠁⠀⢀⢧⠀⠀⠀⠀⠀⠀⠀⠈⠻⣷⡉⠳⣄⠀⠀⠀⠀⢀⣠⠤⠄⠸⣿⡇⠀⡇⠀⠀⠀⠈⡇⠙⣜⢍⠲⢄⡇⠀⠀
⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⠀⠀⠀⢰⡡⠔⠚⡆⡆⡿⠛⢢⠀⣈⠆⡱⠀⠼⡀⠀⠀⠠⣀⡀⠀⠀⠀⠈⢿⣦⡀⠀⠀⠀⠀⠁⠀⠀⠀⠀⣿⣧⠀⡟⠈⢲⠄⠀⡇⠀⠈⢪⠱⡄⠁⠀⠀
⠀⠀⠀⠀⠀⠀⢀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⡼⢀⡠⠖⠃⣃⣷⠀⠀⣗⡩⠚⠁⡄⠀⢧⠀⠀⠀⠀⠁⠀⠂⠀⠀⠀⠑⢾⢢⡀⠀⠀⠀⣀⡠⠀⠀⡝⣯⢸⠛⠒⠺⡇⠀⢧⢄⣀⡀⠱⡌⢆⠀⠀
⠀⠀⠀⠀⠀⢀⠇⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⢆⡀⠀⠀⠀⠀⠀⠀⢠⠋⠁⡠⠔⠋⠁⠀⢡⢸⠁⠀⠀⣰⠀⠀⠸⡄⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠳⣝⢖⠀⠉⠁⠀⠀⠀⢃⢺⣘⠀⠀⠀⠃⠀⢾⠦⠤⢌⣉⣘⠀⠳⡄
⠀⠀⠀⠀⠀⢸⠀⠀⠀⠈⡍⠒⠤⡀⠀⠀⠀⠀⠘⢦⡀⡀⠀⠀⠀⡸⠟⠉⠀⠀⠀⠀⡔⠹⣳⠀⠀⠀⡏⠀⠀⠀⢣⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠻⣕⢄⠀⠀⠀⠀⣸⢸⡷⠀⠀⠀⢠⠀⢻⢦⠀⠀⠀⠀⠈⠉⠉
⠀⠀⠀⠀⠀⠘⡆⠀⠀⠀⢣⠀⠀⢑⣀⣀⣀⣀⣀⠀⡏⠀⠀⠤⠊⠀⠀⠀⠀⢀⡴⠏⠒⠚⠉⡆⠀⠀⠃⠀⠀⠀⠘⡀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢈⡳⣝⠢⠤⣔⣫⢼⣧⠀⠀⠀⢸⠀⠘⢆⠑⡄⠀⠀⠀⠀⠀
⠀⠀⠀⠀⠀⠀⣽⡄⢀⣀⠬⠒⠛⠉⠀⠀⠀⠠⡌⢉⢻⡀⠀⠀⠀⠀⠀⠀⠈⠁⠀⠀⠀⠀⠐⢹⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠈⠙⠋⢹⣿⣶⣯⠀⠀⠀⠸⠀⠀⠈⢢⠈⢢⠀⠀⠀⠀
⠀⠀⠀⠀⠀⢠⣿⠖⠩⡀⢆⡙⠀⡀⢐⣀⣀⣀⠘⡂⠄⢳⠀⠀⠀⠀⠀⠀⠀⠀⢀⡠⠴⡏⠀⢸⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⢿⣿⣧⠀⠀⠀⠈⡅⠀⠀⠀⠱⡀⠑⡄⠀⠀
⠀⠀⠀⠀⢀⡼⡇⠀⢀⡷⠞⠓⠈⠉⠀⠀⠀⠀⠉⠉⠉⠘⠣⡄⠀⠀⠀⠀⠀⠀⠈⠀⠀⡀⠀⠸⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠀⠘⣿⣿⣇⠀⠀⠀⠀⠀⠀⠀⠀⠘⠆⠀⠠⠀
*/

