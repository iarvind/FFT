# FFT - Fast Fourier Transform

A C++ implementation of the Fast Fourier Transform (FFT) algorithm for polynomial multiplication using the Cooley-Tukey divide-and-conquer approach.

## Overview

This project implements an efficient FFT-based polynomial multiplication algorithm. The application takes two polynomials as input and computes their product using FFT-based convolution, which significantly reduces the time complexity from O(n²) (naive convolution) to O(n log n).

## Algorithm Background

### What is FFT?

The Fast Fourier Transform (FFT) is an efficient algorithm to compute the Discrete Fourier Transform (DFT) and its inverse. It reduces the complexity from O(n²) to O(n log n) by using a divide-and-conquer approach.

### FFT for Polynomial Multiplication

Polynomial multiplication using FFT involves these steps:

1. **Evaluation**: Transform both polynomials from coefficient representation to point-value form using DFT
2. **Point-wise Multiplication**: Multiply the evaluated polynomials at each point
3. **Interpolation**: Transform the product back to coefficient form using inverse FFT (interpolation)

### Cooley-Tukey Algorithm

The implementation uses the Cooley-Tukey radix-2 recursive FFT algorithm, which:
- Recursively divides the DFT into smaller sub-problems
- Computes even and odd indexed elements separately
- Combines results using the butterfly operation

### Time Complexity

| Method | Complexity |
|--------|------------|
| Naive Convolution | O(n²) |
| FFT-based | O(n log n) |

Where n is the degree of the resulting polynomial.

## Building

### Compilation

Compile the project using g++:

```bash
g++ -o fft main.cpp -std=c++11
```

### Requirements

- C++ compiler with C++11 support (g++ 4.8+)
- Standard C++ libraries (no external dependencies)

### Build Flags (Optional)

For debugging:
```bash
g++ -o fft main.cpp -std=c++11 -DDEBUG
```

## Usage

### Input Format

The program accepts the following input format:

1. First line: Two integers representing the degree bounds of polynomials A and B
2. Next lines: Coefficients of polynomial A (from lowest degree to highest)
3. Final lines: Coefficients of polynomial B (from lowest degree to highest)

### Interactive Example

```
degree bound of A and B respectively?
3 2
Enter coeff. of A(x) (starting from lower order including 0): 
1 2 3 4
Enter coeff. of B(x): 
1 2 3
```

This input represents:
- A(x) = 1 + 2x + 3x² + 4x³
- B(x) = 1 + 2x + 2x²
- Degree bounds: A has degree 3, B has degree 2

### Output Format

The program outputs:
1. `MULTI_FFT` - Header line
2. Coefficients of the resulting polynomial (from lowest to highest degree)
3. Execution time in seconds

### Sample Output

```
MULTI_FFT
1 4 9 12 11 12 12 
Time: 0.000123
```

This represents: C(x) = 1 + 4x + 9x² + 12x³ + 11x⁴ + 12x⁵ + 12x⁶

## Code Structure

### The `fft` Class

The project is organized around an `fft` class with the following components:

#### Constructor `fft(int &n1, int &n2)`
- Takes the degree bounds of two polynomials
- Reads coefficients for both polynomials from standard input
- Stores them in vectors A and B

#### `setupDegree()`
- Calculates the required FFT size
- Finds the smallest power of 2 that is greater than or equal to (na + nb - 1)
- This ensures efficient FFT computation with zero-padding

#### `DFT(vector<double> &V)`
- Performs the forward Discrete Fourier Transform
- Uses recursive Cooley-Tukey algorithm
- Takes a vector of real numbers and returns complex frequency domain representation
- Base case: n=1 returns the single element as a complex number

#### `interpolation(vector<complex<double>> &V)`
- Performs inverse FFT (interpolation)
- Similar to DFT but uses ω⁻¹ instead of ω
- Converts from frequency domain back to coefficient form

#### `fastFourierTransformation()`
- Main method orchestrating the polynomial multiplication
- Steps:
  1. Calls `setupDegree()` to calculate FFT size
  2. Zero-pads both input polynomials to the calculated size
  3. Evaluates both polynomials using `DFT()`
  4. Performs point-wise multiplication of results
  5. Applies `interpolation()` to get coefficients
  6. Calls `finalise()` to normalize and extract results
  7. Outputs the product polynomial and execution time

#### `finalise()`
- Normalizes the result by dividing by new_n (FFT size)
- Extracts real parts of complex results
- Produces the final coefficient vector C

### Main Function Flow

```
1. Read degree bounds of polynomials A and B
2. Create fft object (reads coefficients)
3. Call fastFourierTransformation()
4. Output result and timing information
```

## Technical Details

### Zero-Padding

The implementation uses zero-padding to the nearest power of 2. This is required because:
- The Cooley-Tukey FFT algorithm works most efficiently when n is a power of 2
- The minimum FFT size is (degree_A + degree_B + 1)

### Complex Numbers

The implementation uses `<complex>` library for complex number arithmetic:
- `complex<double>` for higher precision
- Polar representation using cos and sin functions

### Performance Measurement

Execution time is measured using `<ctime>`:
- Uses `clock_t` and `CLOCKS_PER_SEC`
- Measures the entire FFT process including setup and interpolation

### Precision

- Uses `double` for coefficient storage
- Results are normalized by dividing by FFT size to get accurate coefficients

## Compilation and Execution

A complete example:

```bash
# Compile
g++ -o fft main.cpp -std=c++11

# Run
./fft
```

When prompted, enter:
- First: Degree bounds (e.g., `3 2`)
- Second: Coefficients of A (e.g., `1 2 3 4`)
- Third: Coefficients of B (e.g., `1 2 3`)

## Verification

To verify the implementation works correctly, you can compute:
- A(x) = 1 + 2x (degree 1)
- B(x) = 1 + 2x (degree 1)
- Expected: C(x) = 1 + 4x + 4x²

Input:
```
2 2
1 2
1 2
```

Expected output:
```
MULTI_FFT
1 4 4 
Time: <small value>
```

## License

This is an educational implementation of the FFT algorithm for polynomial multiplication.
