# 41443132

## 申論及開發報告

這份作業改用正交鏈結串列實作稀疏矩陣的運算，讓非零元素同時串接在列環狀串列與行環狀串列上，共用標頭節點並以維度節點記錄矩陣大小，記憶體管理直接用標準的 `new` 與 `delete` 回收節點，不另外做可用空間串列，也不依賴 `std::vector`。

## 解題說明

每個節點包含 `rowLink`、`colLink`、`row`、`col` 與 `value`，其中列方向透過 `rowLink` 依列遞增、同列依行遞增串成環狀串列，行方向透過 `colLink` 依行遞增、同行依列遞增串成環狀串列。標頭節點串接成環狀結構索引各列與各行，暫存指標表改用 `new MatrixNode*` 與 `delete[]` 管理。輸入運算子先讀入矩陣維度，再逐行讀取 `(row, col, value)` 三元組並依序插入串列，輸出運算子則依列與行順序印出非零元素。複製建構子與指定運算子皆做深拷貝並處理自我賦值，解構子走訪所有配置節點並以 `delete` 釋放。加法與減法沿著列同步走訪合併同座標元素，乘法累加對應列與行的乘積，轉置則交換座標重新插入。

## 程式實作

```cpp
#include <iostream>

using namespace std;

struct MatrixNode {
    bool isHead;
    MatrixNode* rowLink;
    MatrixNode* colLink;
    int row;
    int col;
    int value;

    MatrixNode(bool head = false, int r = 0, int c = 0, int v = 0)
        : isHead(head), rowLink(this), colLink(this), row(r), col(c), value(v) {}
};

class Matrix {
private:
    MatrixNode* headNode;
    int rows;
    int cols;
    int terms;

    int MaxDim(int r, int c) const {
        return (r > c) ? r : c;
    }

    MatrixNode** BuildHeaders(MatrixNode* root, int dim, int& count) const {
        count = 0;
        if (root == nullptr || dim <= 0) return nullptr;
        MatrixNode** headers = new MatrixNode*[dim];
        MatrixNode* cur = root->rowLink;
        while (cur != root && count < dim) {
            headers[count++] = cur;
            cur = cur->rowLink;
        }
        return headers;
    }

    void Clear() {
        if (headNode == nullptr) return;

        int maxDim = MaxDim(rows, cols);
        int idx = 0;
        MatrixNode** headers = BuildHeaders(headNode, maxDim, idx);

        if (headers != nullptr) {
            for (int i = 0; i < idx; ++i) {
                MatrixNode* h = headers[i];
                MatrixNode* p = h->rowLink;
                while (p != h) {
                    MatrixNode* nxt = p->rowLink;
                    delete p;
                    p = nxt;
                }
                delete h;
            }
            delete[] headers;
        }

        delete headNode;
        headNode = nullptr;
        rows = 0;
        cols = 0;
        terms = 0;
    }

    void InitEmpty(int r, int c) {
        rows = r;
        cols = c;
        terms = 0;
        headNode = new MatrixNode(true, r, c, 0);

        int maxDim = MaxDim(rows, cols);
        if (maxDim <= 0) {
            headNode->rowLink = headNode;
            headNode->colLink = headNode;
            return;
        }

        MatrixNode** headers = new MatrixNode*[maxDim];
        for (int i = 0; i < maxDim; ++i) {
            headers[i] = new MatrixNode(true, 0, 0, 0);
        }

        for (int i = 0; i < maxDim; ++i) {
            MatrixNode* nextH = (i + 1 < maxDim) ? headers[i + 1] : headNode;
            headers[i]->rowLink = nextH;
            headers[i]->colLink = nextH;
        }
        headNode->rowLink = headers[0];
        headNode->colLink = headers[0];

        delete[] headers;
    }

    void InsertTerm(int r, int c, int v) {
        if (v == 0 || r < 0 || r >= rows || c < 0 || c >= cols) return;

        int maxDim = MaxDim(rows, cols);
        int idx = 0;
        MatrixNode** headers = BuildHeaders(headNode, maxDim, idx);
        if (headers == nullptr || r >= idx || c >= idx) {
            delete[] headers;
            return;
        }

        MatrixNode* rHead = headers[r];
        MatrixNode* prevR = rHead;
        MatrixNode* pR = rHead->rowLink;
        while (pR != rHead && pR->col < c) {
            prevR = pR;
            pR = pR->rowLink;
        }
        if (pR != rHead && pR->col == c) {
            pR->value += v;
            if (pR->value == 0) {
                prevR->rowLink = pR->rowLink;
                MatrixNode* cHead = headers[c];
                MatrixNode* prevC = cHead;
                MatrixNode* pC = cHead->colLink;
                while (pC != cHead && pC != pR) {
                    prevC = pC;
                    pC = pC->colLink;
                }
                if (pC == pR) {
                    prevC->colLink = pR->colLink;
                }
                delete pR;
                --terms;
            }
            delete[] headers;
            return;
        }

        MatrixNode* node = new MatrixNode(false, r, c, v);
        node->rowLink = pR;
        prevR->rowLink = node;

        MatrixNode* cHead = headers[c];
        MatrixNode* prevC = cHead;
        MatrixNode* pC = cHead->colLink;
        while (pC != cHead && pC->row < r) {
            prevC = pC;
            pC = pC->colLink;
        }
        node->colLink = pC;
        prevC->colLink = node;
        ++terms;

        delete[] headers;
    }

    void CopyFrom(const Matrix& a) {
        Clear();
        InitEmpty(a.rows, a.cols);

        int maxDim = MaxDim(a.rows, a.cols);
        int idx = 0;
        MatrixNode** headers = BuildHeaders(a.headNode, maxDim, idx);
        if (headers == nullptr) return;

        for (int r = 0; r < a.rows && r < idx; ++r) {
            MatrixNode* h = headers[r];
            for (MatrixNode* p = h->rowLink; p != h; p = p->rowLink) {
                InsertTerm(p->row, p->col, p->value);
            }
        }
        delete[] headers;
    }

public:
    Matrix(int r = 0, int c = 0) : headNode(nullptr), rows(0), cols(0), terms(0) {
        InitEmpty(r, c);
    }

    Matrix(const Matrix& a) : headNode(nullptr), rows(0), cols(0), terms(0) {
        CopyFrom(a);
    }

    const Matrix& operator=(const Matrix& a) {
        if (this != &a) {
            CopyFrom(a);
        }
        return *this;
    }

    ~Matrix() {
        Clear();
    }

    Matrix operator+(const Matrix& b) const {
        Matrix res(rows, cols);
        if (rows != b.rows || cols != b.cols) return res;

        int idxA = 0, idxB = 0;
        MatrixNode** hA = BuildHeaders(headNode, MaxDim(rows, cols), idxA);
        MatrixNode** hB = BuildHeaders(b.headNode, MaxDim(b.rows, b.cols), idxB);

        for (int r = 0; r < rows; ++r) {
            MatrixNode* p = (hA && r < idxA) ? hA[r]->rowLink : nullptr;
            MatrixNode* endA = (hA && r < idxA) ? hA[r] : nullptr;
            MatrixNode* q = (hB && r < idxB) ? hB[r]->rowLink : nullptr;
            MatrixNode* endB = (hB && r < idxB) ? hB[r] : nullptr;

            while (p != endA && q != endB) {
                if (p->col == q->col) {
                    res.InsertTerm(r, p->col, p->value + q->value);
                    p = p->rowLink;
                    q = q->rowLink;
                } else if (p->col < q->col) {
                    res.InsertTerm(r, p->col, p->value);
                    p = p->rowLink;
                } else {
                    res.InsertTerm(r, q->col, q->value);
                    q = q->rowLink;
                }
            }
            while (p != endA) {
                res.InsertTerm(r, p->col, p->value);
                p = p->rowLink;
            }
            while (q != endB) {
                res.InsertTerm(r, q->col, q->value);
                q = q->rowLink;
            }
        }

        delete[] hA;
        delete[] hB;
        return res;
    }

    Matrix operator-(const Matrix& b) const {
        Matrix res(rows, cols);
        if (rows != b.rows || cols != b.cols) return res;

        int idxA = 0, idxB = 0;
        MatrixNode** hA = BuildHeaders(headNode, MaxDim(rows, cols), idxA);
        MatrixNode** hB = BuildHeaders(b.headNode, MaxDim(b.rows, b.cols), idxB);

        for (int r = 0; r < rows; ++r) {
            MatrixNode* p = (hA && r < idxA) ? hA[r]->rowLink : nullptr;
            MatrixNode* endA = (hA && r < idxA) ? hA[r] : nullptr;
            MatrixNode* q = (hB && r < idxB) ? hB[r]->rowLink : nullptr;
            MatrixNode* endB = (hB && r < idxB) ? hB[r] : nullptr;

            while (p != endA && q != endB) {
                if (p->col == q->col) {
                    res.InsertTerm(r, p->col, p->value - q->value);
                    p = p->rowLink;
                    q = q->rowLink;
                } else if (p->col < q->col) {
                    res.InsertTerm(r, p->col, p->value);
                    p = p->rowLink;
                } else {
                    res.InsertTerm(r, q->col, -q->value);
                    q = q->rowLink;
                }
            }
            while (p != endA) {
                res.InsertTerm(r, p->col, p->value);
                p = p->rowLink;
            }
            while (q != endB) {
                res.InsertTerm(r, q->col, -q->value);
                q = q->rowLink;
            }
        }

        delete[] hA;
        delete[] hB;
        return res;
    }

    Matrix operator*(const Matrix& b) const {
        Matrix res(rows, b.cols);
        if (cols != b.rows) return res;

        int idxA = 0, idxB = 0;
        MatrixNode** hA = BuildHeaders(headNode, MaxDim(rows, cols), idxA);
        MatrixNode** hB = BuildHeaders(b.headNode, MaxDim(b.rows, b.cols), idxB);

        for (int r = 0; r < rows && hA && r < idxA; ++r) {
            MatrixNode* hr = hA[r];
            for (MatrixNode* p = hr->rowLink; p != hr; p = p->rowLink) {
                int k = p->col;
                if (!hB || k >= idxB) continue;
                MatrixNode* hk = hB[k];
                for (MatrixNode* q = hk->rowLink; q != hk; q = q->rowLink) {
                    res.InsertTerm(r, q->col, p->value * q->value);
                }
            }
        }

        delete[] hA;
        delete[] hB;
        return res;
    }

    Matrix Transpose() const {
        Matrix res(cols, rows);
        int idx = 0;
        MatrixNode** headers = BuildHeaders(headNode, MaxDim(rows, cols), idx);
        if (headers == nullptr) return res;

        for (int r = 0; r < rows && r < idx; ++r) {
            MatrixNode* h = headers[r];
            for (MatrixNode* p = h->rowLink; p != h; p = p->rowLink) {
                res.InsertTerm(p->col, p->row, p->value);
            }
        }

        delete[] headers;
        return res;
    }

    friend istream& operator>>(istream& is, Matrix& m) {
        int r, c;
        if (!(is >> r >> c)) return is;
        m.Clear();
        m.InitEmpty(r, c);

        int rowIdx, colIdx, val;
        while (is >> rowIdx >> colIdx >> val) {
            m.InsertTerm(rowIdx, colIdx, val);
        }
        return is;
    }

    friend ostream& operator<<(ostream& os, const Matrix& m) {
        os << m.rows << " " << m.cols << " " << m.terms << "\n";
        int idx = 0;
        MatrixNode** headers = BuildHeaders(m.headNode, m.MaxDim(m.rows, m.cols), idx);
        if (headers == nullptr) return os;

        for (int r = 0; r < m.rows && r < idx; ++r) {
            MatrixNode* h = headers[r];
            for (MatrixNode* p = h->rowLink; p != h; p = p->rowLink) {
                os << p->row << " " << p->col << " " << p->value << "\n";
            }
        }

        delete[] headers;
        return os;
    }
};

int main() {
    Matrix m1, m2;
    cin >> m1;
    cout << "m1:\n" << m1;

    Matrix m3(m1);
    m2 = m1;

    cout << "m1 + m2:\n" << (m1 + m2);
    cout << "m1 - m2:\n" << (m1 - m2);
    cout << "m1 * m3:\n" << (m1 * m3.Transpose());
    cout << "Transpose(m1):\n" << m1.Transpose();

    return 0;
}
```

## 效能分析

輸入與輸出運算的時間複雜度為 $O(r + c + t)$，其中 $r$、$c$ 為矩陣維度，$t$ 為非零項數。複製建構子與指定運算子的時間複雜度為 $O(r + c + t)$，空間複雜度為 $O(r + c + t)$。解構子走訪並釋放節點的時間複雜度為 $O(r + c + t)$，空間複雜度為 $O(1)$。加法與減法逐列合併兩矩陣非零項，時間複雜度為 $O(r + c + t_1 + t_2)$。乘法在最壞情況下需走訪各列非零項並累加至結果矩陣，時間複雜度約為 $O(t_1 \cdot t_2)$；轉置時間複雜度為 $O(r + c + t)$。相較於傳統三元組陣列，正交串列在動態插入與同列合併時不需搬移整段陣列，但指標欄位多、快取局部性較差。

## 測試與驗證

測試輸入矩陣維度與遞增三元組序列，確認 `operator>>` 與 `operator<<` 皆依列與行順序輸出且保留非零項數。測試同座標相加或相減為零時會移除節點並更新項數，同時驗證 `operator+`、`operator-`、`operator*` 與 `Transpose` 在維度相符與不相符時的行為。最後以複製建構子、自我指定與解構子測試，確認 `delete` 與 `delete[]` 回收後無記憶體洩漏或當機。