import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import simpson

# Параметры антенны
f = 10.5e9
c = 3e8
lam = c / f
l = 0.5 * 0.9 * lam
k = 2 * np.pi / lam

# Углы
theta = np.linspace(1e-4, np.pi - 1e-4, 2000) # создаем массив углов
theta_deg = np.rad2deg(theta)                 # раданы в градусы

# Поле
def E_theta(t):  # функция принимает массив углов
    num = np.cos(k * l * np.cos(t)) - np.cos(k * l) # числитель
    den = np.sin(t) # знаменатель
    den[den == 0] = 1e-12 # средство защиты
    return num / den # ну и возврат

# Нормировка диаграммы по полю
F = np.abs(E_theta(theta)) # получаем массив значений
F /= np.max(F) # делим весь массив на его максимал (третья)

# Рассчет КНД
Dmax = 2 / simpson(F**2 * np.sin(theta), theta)
D = F**2 * Dmax # формула (четвертая)
D_db = 10 * np.log10(D) # в децибелы

print(f"D_max = {Dmax:.3f} раз, {10*np.log10(Dmax):.2f} дБ")

# Данные CST
data = np.loadtxt("cst.txt", skiprows=2) # читаем файл
theta_cst = data[:, 0]                   # первый столбец
D_cst = data[:, 2]                       # третий столбец
D_cst_db = 10 * np.log10(D_cst)          # Переводим 

# --- Графики ---

# 1) Декарт, линейный
plt.figure()
plt.plot(theta_deg, D, label="Аналитическое")
plt.plot(theta_cst, D_cst, '--', label="CST")
plt.xlabel("θ, градусы")
plt.ylabel("D(θ), раз")
plt.grid()
plt.legend()
plt.tight_layout()

# 2) Декарт, дБ
plt.figure()
plt.plot(theta_deg, D_db, label="Аналитическое")
plt.plot(theta_cst, D_cst_db, '--', label="CST")
plt.xlabel("θ, градусы")
plt.ylabel("D(θ), дБ")
plt.grid()
plt.legend()
plt.tight_layout()

# 3) Полярный, линейный
plt.figure(figsize=(6, 6))
ax = plt.subplot(111, projection='polar')
ax.plot(theta, D, label="Аналитическое")
ax.plot(np.deg2rad(theta_cst), D_cst, '--', label="CST")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.legend()

# 4) Полярный, дБ
plt.figure(figsize=(6, 6))
ax = plt.subplot(111, projection='polar')
ax.plot(theta, D_db, label="Аналитическое")
ax.plot(np.deg2rad(theta_cst), D_cst_db, '--', label="CST")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.legend()

plt.show()