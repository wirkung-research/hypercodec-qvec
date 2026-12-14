CC       := gcc
CFLAGS   := -Iinclude -std=c11 -O3 -mgeneral-regs-only -mno-sse -mno-avx \
            -Wall -Wextra -Werror -Wno-unused-function
LDFLAGS  :=

CORE_SRCS := src/common.c src/causwt8_golay24.c src/walsh_kerr_q40_24.c \
             src/mrailv4_prsm01.c src/morphisms.c
CORE_HDRS := include/hypercodec_qvec_abi.h include/hypercodec_qvec.h

TARGET    := libhypercodec_qvec.so
TEST_BIN  := tests/verify_hypercodec_qvec

.PHONY: all test verify clean

all: $(TARGET) $(TEST_BIN) verify

$(TARGET): $(CORE_SRCS) $(CORE_HDRS)
	$(CC) $(CFLAGS) -fPIC -shared $(CORE_SRCS) -o $(TARGET) $(LDFLAGS)

$(TEST_BIN): tests/verify_hypercodec_qvec.c $(TARGET)
	$(CC) $(CFLAGS) tests/verify_hypercodec_qvec.c -L. -Wl,-rpath,'$$ORIGIN/..' -lhypercodec_qvec $(LDFLAGS) -o $(TEST_BIN)

test: $(TARGET) $(TEST_BIN)
	./$(TEST_BIN)

verify: $(TARGET) $(TEST_BIN)
	@for bin in $(TARGET) $(TEST_BIN); do \
		hw_fp=$$(objdump -d "$$bin" | awk -F'\t' 'NF>=3{split($$3,a," "); print a[1]}' | grep -Eic '^(f(ld|st|add|sub|mul|div|com|chs|abs|sqrt|sin|cos)|v?(add|sub|mul|div|sqrt|min|max|fmadd|fmsub|cvt|comi|ucomi|mov)[sp][sd]$$)' || true); \
		blas=$$(nm -u "$$bin" 2>/dev/null | grep -Eic 'cblas_|dgemm_|LAPACKE_|openblas|libblas' || true); \
		echo "[ZERO-FP GATE] $$bin: HW_FP=$$hw_fp BLAS=$$blas"; \
		test "$$hw_fp" -eq 0 && test "$$blas" -eq 0; \
	done

clean:
	rm -f $(TARGET) $(TEST_BIN) *.o src/*.o tests/*.o
