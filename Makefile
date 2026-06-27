
_matrix_cffi.cpython-312-x86_64-linux-gnu.so: matrix.c matrix.h matmul.c matmul.h build_cffi.py
	./build_cffi.py
	rm -f _matrix_cffi.c *.o

clean:
	rm -f _matrix_cffi.c *.o
	rm -f _matrix_cffi.cpython-312-x86_64-linux-gnu.so
