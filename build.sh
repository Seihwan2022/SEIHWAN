#!/bin/bash

# MolViewer Build Script
# Builds C++ modules for high-performance molecular calculations

set -e

echo "======================================"
echo "MolViewer Build Script"
echo "======================================"

# Check if we're in a virtual environment
if [ -z "$VIRTUAL_ENV" ]; then
    echo "WARNING: No virtual environment detected!"
    echo "It's recommended to run this in a virtual environment."
    read -p "Continue anyway? (y/n) " -n 1 -r
    echo
    if [[ ! $REPLY =~ ^[Yy]$ ]]; then
        exit 1
    fi
fi

# Check for required tools
echo "Checking for required tools..."

if ! command -v cmake &> /dev/null; then
    echo "ERROR: cmake not found. Please install cmake first."
    echo "  Ubuntu/Debian: sudo apt-get install cmake"
    echo "  macOS: brew install cmake"
    echo "  Windows: Download from https://cmake.org/"
    exit 1
fi

if ! command -v python3 &> /dev/null; then
    echo "ERROR: python3 not found. Please install Python 3.8 or higher."
    exit 1
fi

# Check C++ compiler
if command -v g++ &> /dev/null; then
    echo "Found g++ compiler"
elif command -v clang++ &> /dev/null; then
    echo "Found clang++ compiler"
else
    echo "ERROR: No C++ compiler found (g++ or clang++)"
    echo "  Ubuntu/Debian: sudo apt-get install build-essential"
    echo "  macOS: xcode-select --install"
    exit 1
fi

echo "All required tools found!"
echo

# Install Python dependencies
echo "Installing Python dependencies..."
pip install -r requirements.txt

# Build C++ module
echo
echo "Building C++ module..."
python setup.py build_ext --inplace

if [ $? -eq 0 ]; then
    echo
    echo "======================================"
    echo "Build completed successfully!"
    echo "======================================"
    echo
    echo "To run the application:"
    echo "  python app.py"
    echo
    echo "Then open your browser to:"
    echo "  http://localhost:5000/viewer"
    echo
else
    echo
    echo "======================================"
    echo "Build failed!"
    echo "======================================"
    echo
    echo "The application will still work but without C++ acceleration."
    echo "You can run it with:"
    echo "  python app.py"
    echo
    exit 1
fi
