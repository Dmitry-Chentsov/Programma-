import numpy as np
import matplotlib.pyplot as plt
import xml.etree.ElementTree as ET
from scipy.special import spherical_jn, spherical_yn

C = 3e8  # скорость света

def read_variant_parameters(filename, variant_number):
    f = open(filename, "r", encoding="utf-8")
    #Читаем файл построчно
    for line in f:
        #пропускаем пустые строки
        if line.strip() and not line.startswith("#"):
            #разбиваем строку на элементы
            p = line.split()
            if int(p[0]) == variant_number:
                return float(p[1]), float(p[2]), float(p[3])

def get_n_max(k, r):
    #ka --- параметр k, тобишь волновое число
    ka = k * r
    #эмпирическая формула оценки максимального порядка суммы
    return int(np.ceil(ka + 4*(ka**(1/3)) + 2))

#получим частоту и радиус сферы
def calculate_rcs(f, r):
    λ = C / f                     # длина волны
    k = 2*np.pi / λ               # волновое число
    x = k * r                     # аргумент функций
    n_max = get_n_max(k, r)       # максимальный порядок суммы
    S = 0                         # начальное значение суммы

    for n in range(1, n_max+1):   # суммируем от 1 до n_max
        jn = spherical_jn(n, x)
        yn = spherical_yn(n, x)
        hn = jn + 1j*yn           # фоммула Ганкеля (четвертая)

        jn1 = spherical_jn(n-1, x) # значения для третьей формулы]
        yn1 = spherical_yn(n-1, x)                              #]
        hn1 = jn1 + 1j*yn1                                      #]

        a_n = jn / hn                           # (вторая) формула
        b_n = (x*jn1 - n*jn) / (x*hn1 - n*hn)   # (третья) формула

        S += ((-1)**n)*(n+0.5)*(b_n - a_n)      # часть суммы (первой) ыормулы

    σ = (λ**2/np.pi) * abs(S)**2                # итоговая формула ЭПР (первая)
    return σ

# создаем в XML файл
def save_to_xml(filename, freqs, sigmas, D, fmin, fmax, variant):
    root = ET.Element("rcs")
    inp = ET.SubElement(root, "input")
    ET.SubElement(inp, "variant").text = str(variant)
    ET.SubElement(inp, "D").text = str(D)
    ET.SubElement(inp, "fmin").text = str(fmin)
    ET.SubElement(inp, "fmax").text = str(fmax)
    res = ET.SubElement(root, "results")
    for f, s in zip(freqs, sigmas):
        p = ET.SubElement(res, "point")
        ET.SubElement(p, "f").text = str(f)
        ET.SubElement(p, "rcs").text = str(s)
    # сохраняем в XML флайл
    ET.ElementTree(root).write(filename, encoding="utf-8", xml_declaration=True)

def main():
    variant = 20
    D, fmin, fmax = read_variant_parameters("variants.txt", variant)
    r = D/2                                         # радиус сферы
    freqs = np.linspace(fmin, fmax, 200)            # массив частот
    sigmas = [calculate_rcs(f, r) for f in freqs]   # ЭПР для каждой частоты

    # График
    plt.plot(freqs, sigmas)
    plt.xlabel("f (Гц)")
    plt.ylabel("ЭПР (м²)")
    plt.grid(True)
    plt.savefig("rcs_plot.png", dpi=200)

    save_to_xml("rcs_result.xml", freqs, sigmas, D, fmin, fmax, variant)

main()