#include <iostream>
using namespace std;

void gaussJordan2by3(double matrix[2][3]) {
    // Step 1: Make matrix[0][0] = 1
    double factor = matrix[0][0];
    for (int j = 0; j < 3; j++) matrix[0][j] /= factor;

    // Step 2: Make matrix[1][0] = 0
    factor = matrix[1][0];
    for (int j = 0; j < 3; j++) matrix[1][j] -= factor * matrix[0][j];

    // Step 3: Make matrix[1][1] = 1
    factor = matrix[1][1];
    for (int j = 0; j < 3; j++) matrix[1][j] /= factor;

    // Step 4: Make matrix[0][1] = 0
    factor = matrix[0][1];
    for (int j = 0; j < 3; j++) matrix[0][j] -= factor * matrix[1][j];
}


void printMatrix (double matrix[2][3]) {
    for (int i=0; i<2; i++) {
        for (int j=0; j<3; j++) {
            cout << matrix[i][j] << " ";
        }
        cout << endl;
    }
}
int main() {
    double matrix[2][3];
    matrix[0][0] = 2;
    matrix[0][1] = 1;
    matrix[0][2] = 5;
    matrix[1][0] = 4;
    matrix[1][1] = -3;
    matrix[1][2] = 6;
    printMatrix(matrix);
    gaussJordan2by3(matrix); 
    printMatrix(matrix);
    return 0;

}
