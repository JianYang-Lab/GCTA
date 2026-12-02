set(LLVM_ROOT "C:/Program Files/LLVM" CACHE STRING "LLVM install directory")
set(CMAKE_C_COMPILER "${LLVM_ROOT}/bin/clang.exe")
set(CMAKE_CXX_COMPILER "${LLVM_ROOT}/bin/clang++.exe")

# plink's compiler version assertion rejects modern GCC, so claim 4.9.
add_compile_options(-fgnuc-version=40900)
