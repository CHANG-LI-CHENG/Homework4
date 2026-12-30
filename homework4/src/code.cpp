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
        : isHead(head), rowLink(this), colLink(this), row(r), col(c), value(v) {
    }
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
        MatrixNode** headers = new MatrixNode * [dim];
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

        MatrixNode** headers = new MatrixNode * [maxDim];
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
                }
                else if (p->col < q->col) {
                    res.InsertTerm(r, p->col, p->value);
                    p = p->rowLink;
                }
                else {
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
                }
                else if (p->col < q->col) {
                    res.InsertTerm(r, p->col, p->value);
                    p = p->rowLink;
                }
                else {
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