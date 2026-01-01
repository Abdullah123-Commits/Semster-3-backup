#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>
#include <string>
#include <algorithm>
#include <limits>

using namespace std;

const double EPSILON = 1e-10;

class GaussJordanSolver {
private:
    int n; // Number of equations
    int m; // Number of variables + 1 (for constants)
    vector<vector<double>> matrix;
    int rank;
    bool consistent;
   
public:
    GaussJordanSolver() : n(0), m(0), rank(0), consistent(true) {}
   
    void displayGroupInfo() {
        cout << "=================================================\n";
        cout << "    LINEAR EQUATION SYSTEM SOLVER\n";
        cout << "    (Using Gauss-Jordan Elimination Method)\n";
        cout << "=================================================\n";
        cout << "Group Members: [24K0764, 24K0910, 24K0907]\n";
        cout << "=================================================\n\n";
    }
   
    void readInput() {
        cout << "STEP 1: INPUT THE SYSTEM\n";
        cout << "------------------------\n";
       
        // Get number of equations
        while (true) {
            cout << "Enter number of equations (n): ";
            if (cin >> n && n > 0) {
                break;
            }
            cout << "Invalid input! Please enter a positive integer.\n";
            cin.clear();
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
        }
       
        // Get number of variables
        int variables;
        while (true) {
            cout << "Enter number of variables (m): ";
            if (cin >> variables && variables > 0) {
                break;
            }
            cout << "Invalid input! Please enter a positive integer.\n";
            cin.clear();
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
        }
       
        m = variables + 1; // +1 for constants column
       
        // Initialize matrix
        matrix.resize(n, vector<double>(m, 0.0));
       
        cout << "\nEnter the augmented matrix (coefficients + constants):\n";
        cout << "Format: For each equation, enter " << variables << " coefficients followed by constant\n";
        cout << "Example: For equation 2x + 3y - z = 5, enter: 2 3 -1 5\n\n";
       
        for (int i = 0; i < n; i++) {
            bool valid = false;
            while (!valid) {
                cout << "Equation " << i + 1 << ": ";
                valid = true;
                for (int j = 0; j < m; j++) {
                    if (!(cin >> matrix[i][j])) {
                        cout << "Invalid input! Please enter numbers only.\n";
                        cin.clear();
                        cin.ignore(numeric_limits<streamsize>::max(), '\n');
                        valid = false;
                        break;
                    }
                }
                if (!valid) {
                    cout << "Re-enter equation " << i + 1 << ": ";
                }
            }
        }
       
        cout << "\nInitial augmented matrix:\n";
        printMatrix();
    }
   
    void printMatrix(string message = "") {
        if (!message.empty()) {
            cout << "\n" << message << ":\n";
        }
        cout << string(70, '-') << endl;
       
        // Print column headers
        cout << "        ";
        for (int j = 0; j < m; j++) {
            if (j < m - 1) {
                cout << setw(12) << "x" << j + 1;
            } else {
                cout << setw(12) << "Constant";
            }
        }
        cout << endl;
       
        // Print matrix
        for (int i = 0; i < n; i++) {
            cout << "Row " << setw(2) << i + 1 << ": ";
            for (int j = 0; j < m; j++) {
                if (j == m - 1) {
                    cout << " |"; // Separator before constants
                }
                if (fabs(matrix[i][j]) < EPSILON) {
                    cout << setw(12) << "0.0000";
                } else {
                    cout << setw(12) << fixed << setprecision(4) << matrix[i][j];
                }
            }
            cout << endl;
        }
        cout << string(70, '-') << endl;
    }
   
    // Swap two rows
    void swapRows(int r1, int r2) {
        if (r1 == r2) return;
       
        cout << "\nOperation: R" << r1 + 1 << " ↔ R" << r2 + 1;
        cout << " (Swapping row " << r1 + 1 << " and row " << r2 + 1 << ")\n";
       
        for (int j = 0; j < m; j++) {
            swap(matrix[r1][j], matrix[r2][j]);
        }
       
        printMatrix("After swapping");
    }
   
    // Scale a row by a factor
    void scaleRow(int r, double factor) {
        if (fabs(factor - 1.0) < EPSILON) return;
       
        cout << "\nOperation: R" << r + 1 << " ← " << factor << " × R" << r + 1;
        cout << " (Scaling row " << r + 1 << " by " << factor << ")\n";
       
        for (int j = 0; j < m; j++) {
            matrix[r][j] *= factor;
        }
       
        printMatrix("After scaling");
    }
   
    // Add multiple of one row to another
    void addMultiple(int target, int source, double factor) {
        if (fabs(factor) < EPSILON) return;
       
        cout << "\nOperation: R" << target + 1 << " ← R" << target + 1 << " + (" << factor << ") × R" << source + 1;
        cout << " (Adding " << factor << " times row " << source + 1 << " to row " << target + 1 << ")\n";
       
        for (int j = 0; j < m; j++) {
            matrix[target][j] += factor * matrix[source][j];
        }
       
        printMatrix("After row operation");
    }
   
    // Find pivot for a column starting from given row
    int findPivot(int col, int startRow) {
        // First check if all elements in this column are zero
        bool allZero = true;
        for (int i = startRow; i < n; i++) {
            if (fabs(matrix[i][col]) > EPSILON) {
                allZero = false;
                break;
            }
        }
        if (allZero) return -1;
       
        // Find row with maximum absolute value in this column (partial pivoting)
        int pivotRow = startRow;
        double maxVal = fabs(matrix[startRow][col]);
       
        for (int i = startRow + 1; i < n; i++) {
            if (fabs(matrix[i][col]) > maxVal) {
                maxVal = fabs(matrix[i][col]);
                pivotRow = i;
            }
        }
       
        return pivotRow;
    }
   
    void performGaussJordan() {
        cout << "\n\nSTEP 2: GAUSS-JORDAN ELIMINATION\n";
        cout << "--------------------------------\n";
       
        int row = 0;
        rank = 0;
        consistent = true;
       
        // Process each column (except the constants column)
        for (int col = 0; col < m - 1 && row < n; col++) {
            cout << "\n--- Processing column " << col + 1 << " (variable x" << col + 1 << ") ---\n";
           
            // Find pivot for this column
            int pivotRow = findPivot(col, row);
           
            if (pivotRow == -1) {
                cout << "All entries in this column below row " << row + 1 << " are zero.\n";
                cout << "Variable x" << col + 1 << " will be a free variable (if system is consistent).\n";
                continue; // Skip to next column
            }
           
            // Swap if pivot is not in current row
            if (pivotRow != row) {
                swapRows(row, pivotRow);
            }
           
            // Scale pivot row to make pivot element 1
            double pivot = matrix[row][col];
            if (fabs(pivot) > EPSILON && fabs(pivot - 1.0) > EPSILON) {
                scaleRow(row, 1.0 / pivot);
            }
           
            // Eliminate this column from all other rows
            for (int i = 0; i < n; i++) {
                if (i != row && fabs(matrix[i][col]) > EPSILON) {
                    double factor = -matrix[i][col];
                    addMultiple(i, row, factor);
                }
            }
           
            rank++;
            row++;
        }
       
        // Clean up: round very small numbers to zero
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < m; j++) {
                if (fabs(matrix[i][j]) < EPSILON) {
                    matrix[i][j] = 0.0;
                }
            }
        }
       
        cout << "\n\nSTEP 3: FINAL REDUCED ROW-ECHELON FORM\n";
        cout << "--------------------------------------\n";
        printMatrix("Final Reduced Matrix");
    }
   
    int analyzeSolution() {
        cout << "\n\nSTEP 4: SOLUTION ANALYSIS\n";
        cout << "--------------------------\n";
       
        // Check for inconsistency: 0 = non-zero constant
        for (int i = 0; i < n; i++) {
            bool allZeroCoeff = true;
            for (int j = 0; j < m - 1; j++) {
                if (fabs(matrix[i][j]) > EPSILON) {
                    allZeroCoeff = false;
                    break;
                }
            }
           
            if (allZeroCoeff && fabs(matrix[i][m - 1]) > EPSILON) {
                cout << "Found inconsistency: Row " << i + 1 << " gives 0 = " << matrix[i][m - 1] << "\n";
                return 0; // No solution
            }
        }
       
        // Check for unique or infinite solutions
        if (rank == m - 1) { // rank equals number of variables
            return 1; // Unique solution
        } else {
            return 2; // Infinite solutions
        }
    }
   
    void displayUniqueSolution() {
        cout << "\nRESULT: UNIQUE SOLUTION\n";
        cout << "Rank of coefficient matrix: " << rank << endl;
        cout << "Number of variables: " << m - 1 << endl;
        cout << "Since rank = number of variables, the system has a unique solution.\n\n";
       
        vector<double> sol(m - 1, 0.0);
       
        // Extract solution from reduced matrix
        for (int i = 0; i < rank; i++) {
            for (int j = 0; j < m - 1; j++) {
                if (fabs(matrix[i][j] - 1.0) < EPSILON) {
                    sol[j] = matrix[i][m - 1];
                    break;
                }
            }
        }
       
        cout << "SOLUTION:\n";
        for (int i = 0; i < m - 1; i++) {
            cout << "x" << i + 1 << " = " << fixed << setprecision(6) << sol[i] << endl;
        }
    }
   
    void displayInfiniteSolutions() {
        cout << "\nRESULT: INFINITELY MANY SOLUTIONS\n";
        cout << "Rank of coefficient matrix: " << rank << endl;
        cout << "Number of variables: " << m - 1 << endl;
        cout << "Number of free variables: " << (m - 1) - rank << endl;
        cout << "Since rank < number of variables, the system has infinitely many solutions.\n\n";
       
        // Identify basic and free variables
        vector<bool> isBasic(m - 1, false);
        vector<int> basicVarRow(m - 1, -1);
       
        for (int i = 0; i < rank; i++) {
            for (int j = 0; j < m - 1; j++) {
                if (fabs(matrix[i][j] - 1.0) < EPSILON) {
                    isBasic[j] = true;
                    basicVarRow[j] = i;
                    break;
                }
            }
        }
       
        cout << "Basic variables: ";
        for (int i = 0; i < m - 1; i++) {
            if (isBasic[i]) {
                cout << "x" << i + 1 << " ";
            }
        }
       
        cout << "\nFree variables: ";
        for (int i = 0; i < m - 1; i++) {
            if (!isBasic[i]) {
                cout << "x" << i + 1 << " ";
            }
        }
        cout << "\n\nPARAMETRIC SOLUTION FORM:\n";
       
        // Express basic variables in terms of free variables
        for (int i = 0; i < m - 1; i++) {
            if (isBasic[i]) {
                int row = basicVarRow[i];
                cout << "x" << i + 1 << " = " << fixed << setprecision(4) << matrix[row][m - 1];
               
                for (int j = 0; j < m - 1; j++) {
                    if (!isBasic[j] && fabs(matrix[row][j]) > EPSILON) {
                        if (matrix[row][j] > 0) {
                            cout << " - " << fabs(matrix[row][j]) << " * t" << j + 1;
                        } else {
                            cout << " + " << fabs(matrix[row][j]) << " * t" << j + 1;
                        }
                    }
                }
                cout << endl;
            } else {
                cout << "x" << i + 1 << " = t" << i + 1 << " (free parameter)" << endl;
            }
        }
       
        cout << "\nwhere t1, t2, ... are any real numbers.\n";
    }
   
    void displayNoSolution() {
        cout << "\nRESULT: NO SOLUTION (System is inconsistent)\n";
        cout << "The system of equations has no solution because it contains\n";
        cout << "a contradictory equation of the form 0 = c, where c ≠ 0.\n";
        cout << "This means the equations are inconsistent with each other.\n";
    }
   
    void solve() {
        displayGroupInfo();
        readInput();
        performGaussJordan();
       
        int solutionType = analyzeSolution();
       
        cout << "\n" << string(70, '=') << endl;
        cout << "FINAL RESULT" << endl;
        cout << string(70, '=') << endl;
       
        switch (solutionType) {
            case 0:
                displayNoSolution();
                break;
            case 1:
                displayUniqueSolution();
                break;
            case 2:
                displayInfiniteSolutions();
                break;
        }
    }
   
    // Function to demonstrate all three cases automatically
    void runDemo() {
        cout << "\n\n=================================================\n";
        cout << "        DEMONSTRATION OF ALL THREE CASES\n";
        cout << "=================================================\n\n";
       
        // Case 1: Unique Solution
        cout << "CASE 1: UNIQUE SOLUTION\n";
        cout << "System:\n";
        cout << "2x + 3y = 8\n";
        cout << "4x - y = 2\n";
        cout << "\nPress Enter to solve...";
        cin.ignore();
        cin.get();
       
        n = 2; m = 3;
        matrix = {
            {2, 3, 8},
            {4, -1, 2}
        };
        printMatrix("Initial Matrix");
        performGaussJordan();
        cout << "\n" << string(70, '=') << endl;
        displayUniqueSolution();
       
        cout << "\n\nPress Enter for next case...";
        cin.get();
       
        // Case 2: No Solution
        cout << "\n\nCASE 2: NO SOLUTION (INCONSISTENT)\n";
        cout << "System:\n";
        cout << "x + y = 2\n";
        cout << "2x + 2y = 5\n";
        cout << "\nPress Enter to solve...";
        cin.get();
       
        n = 2; m = 3;
        matrix = {
            {1, 1, 2},
            {2, 2, 5}
        };
        printMatrix("Initial Matrix");
        performGaussJordan();
        cout << "\n" << string(70, '=') << endl;
        displayNoSolution();
       
        cout << "\n\nPress Enter for next case...";
        cin.get();
       
        // Case 3: Infinite Solutions
        cout << "\n\nCASE 3: INFINITELY MANY SOLUTIONS\n";
        cout << "System:\n";
        cout << "x + y + z = 3\n";
        cout << "2x + 2y + 2z = 6\n";
        cout << "3x + 3y + 3z = 9\n";
        cout << "\nPress Enter to solve...";
        cin.get();
       
        n = 3; m = 4;
        matrix = {
            {1, 1, 1, 3},
            {2, 2, 2, 6},
            {3, 3, 3, 9}
        };
        printMatrix("Initial Matrix");
        performGaussJordan();
        cout << "\n" << string(70, '=') << endl;
        displayInfiniteSolutions();
    }
};

void displayMenu() {
    cout << "\n=================================================\n";
    cout << "                MAIN MENU\n";
    cout << "=================================================\n";
    cout << "1. Solve a custom system\n";
    cout << "2. Run complete demonstration (all three cases)\n";
    cout << "3. Exit\n";
    cout << "=================================================\n";
    cout << "Enter your choice (1-3): ";
}

int main() {
    GaussJordanSolver solver;
    solver.displayGroupInfo();
    int choice;
   
    do {
        displayMenu();
        cin >> choice;
       
        switch (choice) {
            case 1:
                solver.solve();
                break;
            case 2:
                solver.runDemo();
                break;
            case 3:
                cout << "\nThank you for using the Linear System Solver!\n";
                cout << "Goodbye!\n";
                break;
            default:
                cout << "\nInvalid choice! Please enter 1, 2, or 3.\n";
        }
       
        if (choice != 3) {
            cout << "\n\nPress Enter to return to main menu...";
            cin.ignore();
            cin.get();
        }
       
    } while (choice != 3);
   
    return 0;
}
