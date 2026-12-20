# Gardenia · Цикл 1 · Правки перед отправкой в журнал

К рукописи **An order-based consistency test for delayed ECCD stabilization times in scalar magnetic-island models**, Revision 3, и файлу **GDN-C01-THEOREMS.md**.

Предлагаемые правки сохраняют уравнения, параметры и численные результаты Revision 3. Английские фрагменты предназначены для вставки в рукопись.

## 1. Что именно фиксируется в сравнении профилей A и B

**§ 2.3, с. 4, после уравнения (4).** Добавить после пояснения нормировки, перед определением функции эффективности.

> We use $I_{\mathrm{cd}}$ as a model current parameter before applying the overlap factor. For comparison, integrating the stated Gaussian as a toroidal current density over a circular poloidal cross-section gives
> $$
> 2\pi\int_0^a r\,j_{\mathrm{cd}}(r)\,dr
> \simeq 2\pi^{3/2}(r_s+\delta)d j_0
> $$
> when the deposition centre lies many deposition widths from both radial boundaries. At zero offset this estimate is twice the current parameter in Eq. (4). We retain the normalization in Eq. (4) throughout. The time data alone cannot distinguish an overall current normalization from a reciprocal rescaling of the geometric efficiency.

Множитель 2 возникает при конкретной геометрической интерпретации плотности тока. Этот расчёт сам по себе не доказывает ошибку в исходной работе. Не удваивать ток в коде и не называть его доказанной винтовой составляющей.

**Согласовать терминологию** только в описании нашего контрольного расчёта. Сравнение при фиксированной мощности инжекции в исходной статье оставить отдельным.

| Место | Исходный фрагмент | Замена |
|---|---|---|
| Abstract | At equal total driven current and immediate activation | With immediate activation and equal model current parameters for both profiles |
| § 3.6, начало | at a prescribed total current | at a prescribed value of $I_{\mathrm{cd}}$ |
| Table 6, подпись | at equal total current | with $I_B(W)=I_A$ |
| § 4.1 | we held the total current fixed | we imposed $I_B(W)=I_A$ |
| Conclusions | Holding the total current fixed at every width | Imposing $I_B(W)=I_A$ at every width |

## 2. Почему используется Lq = 1 м

**С. 3, после фразы “independently of the profiles”.** Добавить численную проверку.

> For the prescribed profile $q(r)=1+3(r/a)^2$, the conventional local scale length at $q(r_s)=3/2$ is
> $$
> \frac{q(r_s)}{q'(r_s)}=\frac{3}{2}r_s\simeq 1.1635\,\mathrm{m}.
> $$
> To reproduce the parameter choice in [7, Sec. 3.2], we retain the prescribed numerical values $L_q=L_p=1$, interpreted here in metres. In particular, the value of $L_q$ used in the MRE is independent of the gradient of the prescribed safety-factor profile.

**Table 1, с. 7.** Для строки масштабов заменить “Source values taken in SI” на “Prescribed in [7, Sec. 3.2], interpreted here in metres”. В исходной работе для этих масштабов приведено число 1. Единицы явно обозначаем как принятую в Gardenia интерпретацию. Вывод для $L_q$ не устанавливает значение $L_p$.

## 3. Почему профиль A быстрее при точном наведении

**§ 4.1.** В абзаце о контрольном расчёте заменить текст от “The result depends on alignment” до конца абзаца.

> At zero offset, the overlap factor is unity for both profiles at every island width. With $I_B(W)=I_A$, the profiles therefore differ in Eq. (4) only through $\eta_{\mathrm{cd}}(W/d)$. Profile A reached the threshold first for all ten initial widths. At nonzero offsets, both the efficiency and the Gaussian overlap depend on the deposition width. Their combined effect favoured A at 1 cm and B at 2 cm. This reversal applies to the prescribed profiles and overlap law.

Речь идёт о немедленном включении при равном модельном токе. При фиксированной мощности инжекции токи могут различаться даже при точном наведении. По трём смещениям нельзя назвать точное положение границы смены преимущества.

## 4. Когда достижима граница 51,75 мс

**GDN-C01-THEOREMS.md, первый абзац «Главный результат».** Заменить целиком, сохранив ссылку на источник.

> **Главный результат.** Для 120 времён из [таблицы 2 Chatziantonaki et al. (2013)](https://www.astro.auth.gr/~isliker/papers/Rutherford_2013.pdf#page=9) при принятых предпосылках не существует общего порядка ширин, согласующего все шесть каналов. Даже если разрешить единый сдвиг от 0 до 2 с, минимальная максимальная поправка к отдельному времени в классе неубывающих функций составляет **51,75 мс**. Она достигается при сдвиге **947,5 мс**. Для строго возрастающих функций **51,75 мс — недостижимый инфимум**. Согласование возможно при любом большем допустимом размере поправки. Если каждое время изменить не более чем на 51,75 мс по модулю, профиль B сохранит преимущество во всех 60 исходных парах.

В разделе «Строгая монотонность» это различие уже доказано. Граница относится к согласованию порядка. Она не гарантирует существования конкретной MRE, воспроизводящей исправленные времена. Сдвиг 947,5 мс не является измеренной задержкой ECCD.

## Перед сборкой PDF

- [ ] Проверить Abstract, § 3.6, Table 6, § 4.1 и Conclusions на единообразие обозначений тока.
- [ ] В Overleaf заменить текстовую ссылку [7] на действующий ключ библиографии и сверить нумерацию после сборки.
- [ ] Проверить, что в начале файла теорем различены минимум и инфимум.
- [ ] Если меняются только приведённые формулировки, пересчёт не требуется. Изменение нормировки в коде или замена $L_q$ потребуют нового расчёта модельных времён.
