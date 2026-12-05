from mpmath import mp, zetazero

mp.dps = 25


def main():
    n_zeros = 2000
    with open("zeros.txt", "w") as f:
        for k in range(1, n_zeros + 1):
            val = mp.nstr(zetazero(k).imag, 18)
            f.write(f"{val}\n")
    print(f"Generated {n_zeros} certified Riemann zeros in zeros.txt.")


if __name__ == "__main__":
    main()
