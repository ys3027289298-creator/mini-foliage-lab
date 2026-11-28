CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: lesion

lesion: src/lesion.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: lesion
	./lesion

clean:
	rm -f lesion
