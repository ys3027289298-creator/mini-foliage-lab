CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: reflection

reflection: src/reflection.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: reflection
	./reflection

clean:
	rm -f reflection
