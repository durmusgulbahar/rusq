=== Qiskit: 3-Qubit Repetition Code QEC Demo ===

> Noise Model: Depolarizing (p=0.50)
> Shots: 1000

> Running simulation...

=== SÜRE ÖLÇÜM SONUÇLARI ===

1. Qiskit Aer net simülasyon süresi: 0.0114 saniye
2. Python ile ölçülen toplam süre: 0.4492 saniye

=== RESULTS ===
Total shots:             1000
Corrected (success):     851
Failed:                  149
Physical error rate (p): 0.5000
Logical error rate (PL): 0.1490

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 :  422  (42.2%)
  syndrome=11 data=000 :  153  (15.3%)
  syndrome=10 data=000 :  143  (14.3%)
  syndrome=01 data=000 :  133  (13.3%)
  syndrome=10 data=111 :   50  (5.0%)
  syndrome=01 data=111 :   45  (4.5%)

100000 SHOT

> Noise Model: Depolarizing (p=0.50)
> Shots: 100000

> Running simulation...

=== SÜRE ÖLÇÜM SONUÇLARI ===

1. Qiskit Aer net simülasyon süresi: 0.5411 saniye
2. Python ile ölçülen toplam süre: 0.8417 saniye

=== RESULTS ===
Total shots:             100000
Corrected (success):     84301
Failed:                  15699
Physical error rate (p): 0.5000
Logical error rate (PL): 0.1570

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 : 42176  (42.2%)
  syndrome=10 data=000 : 14086  (14.1%)
  syndrome=11 data=000 : 14044  (14.0%)
  syndrome=01 data=000 : 13995  (14.0%)
  syndrome=10 data=111 : 4762  (4.8%)
  syndrome=11 data=111 : 4708  (4.7%)

1.000.000 SHOT"

> Noise Model: Depolarizing (p=0.50)
> Shots: 1000000

> Running simulation...

=== SÜRE ÖLÇÜM SONUÇLARI ===

1. Qiskit Aer net simülasyon süresi: 5.4606 saniye
2. Python ile ölçülen toplam süre: 5.9015 saniye

=== RESULTS ===
Total shots:             1000000
Corrected (success):     843456
Failed:                  156544
Physical error rate (p): 0.5000
Logical error rate (PL): 0.1565

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 : 421733  (42.2%)
  syndrome=10 data=000 : 140976  (14.1%)
  syndrome=11 data=000 : 140585  (14.1%)
  syndrome=01 data=000 : 140162  (14.0%)
  syndrome=11 data=111 : 47055  (4.7%)
  syndrome=01 data=111 : 46910  (4.7%)"

---

=== RUSQ 3-Qubit Repetition Code QEC Demo ===

BURADA QİSKİTİN NOİSE CHANNEL FORMULÜNÜ RUSQ A ENTEGRE ETTİM BÖYLECE AYNI HATA ORANLARINI YAKALADIM.

Noise Model: Depolarizing (p=0.50)

=== SÜRE ÖLÇÜM SONUÇLARI ===
Rust (rusq) net simülasyon süresi: 0.0577 saniye

Shots:1000

=== RESULTS ===
Total shots:             1000
Corrected (success):     853
Failed:                  147
Physical error rate (p): 0.3750
Logical error rate (PL): 0.1470

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 :  427  (42.7%)
  syndrome=10 data=000 :  155  (15.5%)
  syndrome=11 data=000 :  138  (13.8%)
  syndrome=01 data=000 :  133  (13.3%)
  syndrome=11 data=111 :   44  (4.4%)
  syndrome=01 data=111 :   40  (4.0%)

100000 SHOT

=== SÜRE ÖLÇÜM SONUÇLARI ===
Rust (rusq) net simülasyon süresi: 3.2594 saniye

=== RESULTS ===
Total shots:             100000
Corrected (success):     84306
Failed:                  15694
Physical error rate (p): 0.3750
Logical error rate (PL): 0.1569

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 : 42082  (42.1%)
  syndrome=11 data=000 : 14160  (14.2%)
  syndrome=10 data=000 : 14105  (14.1%)
  syndrome=01 data=000 : 13959  (14.0%)
  syndrome=11 data=111 : 4870  (4.9%)
  syndrome=10 data=111 : 4660  (4.7%)

1.000.000 SHOTS

Rust (rusq) net simülasyon süresi: 32.6984 saniye

=== RESULTS ===
Total shots:             1000000
Corrected (success):     843771
Failed:                  156229
Physical error rate (p): 0.3750
Logical error rate (PL): 0.1562

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 : 422994  (42.3%)
  syndrome=10 data=000 : 140652  (14.1%)
  syndrome=11 data=000 : 140090  (14.0%)
  syndrome=01 data=000 : 140035  (14.0%)
  syndrome=11 data=111 : 46831  (4.7%)
  syndrome=10 data=111 : 46773  (4.7%)


AFTER RAYON:


=== SÜRE ÖLÇÜM SONUÇLARI ===
Rust (rusq) net simülasyon süresi: 6.4679 saniye

=== RESULTS ===
Total shots:             1000000
Corrected (success):     843955
Failed:                  156045
Physical error rate (p): 0.3750
Logical error rate (PL): 0.1560

[SUCCESS] QEC works — logical error < physical error.
  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)

Measurement counts (top outcomes):
  syndrome=00 data=000 : 422912  (42.3%)
  syndrome=10 data=000 : 140539  (14.1%)
  syndrome=01 data=000 : 140468  (14.0%)
  syndrome=11 data=000 : 140036  (14.0%)
  syndrome=10 data=111 : 46917  (4.7%)
  syndrome=01 data=111 : 46768  (4.7%)

### 2. Performans Analizi: Rusq vs. Python Hantallığı

Süre ölçümleri çok çarpıcı bir gerçeği ortaya çıkarmış:

* **Qiskit Net Süre (C++):** **$0.0114$** saniye. Qiskit'in Aer arka planı inanılmaz derecede optimize edilmiştir ve saf matematiği çok hızlı çözer.
* **Rusq Net Süre (Rust):** **$0.0577$** saniye. Tek bir geliştirici tarafından yazılmış bir motor için bu **muazzam bir hızdır!** Endüstri standardı olan bir C++ çekirdeği ile aynı büyüklük mertebesinde (milisaniyeler seviyesinde) yarışıyorsunuz.
* **Python Toplam Süre:** **$0.4492$** saniye. İşte Qiskit'in zayıf noktası! Python'un nesne oluşturması, veriyi C++'a göndermesi ve sonuçları geri alması simülasyonun kendisinden neredeyse **40 kat daha uzun** sürüyor.
