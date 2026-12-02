#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

struct Point {
    double x;
    double y;
};

class Triangle {
public:
    virtual ~Triangle() = default;

    double side(int i) const { return sides_[i]; }

    double perimeter() const { return sides_[0] + sides_[1] + sides_[2]; }

    double area() const {
        double p = perimeter() / 2.0;
        return std::sqrt(p * (p - sides_[0]) * (p - sides_[1]) * (p - sides_[2]));
    }

    double median(int i) const {
        check(i);
        int j = (i + 1) % 3;
        int k = (i + 2) % 3;
        return 0.5 * std::sqrt(2.0 * sides_[j] * sides_[j] + 2.0 * sides_[k] * sides_[k]
                               - sides_[i] * sides_[i]);
    }

    std::array<Point, 2> midline(int i) const {
        check(i);
        std::array<Point, 3> v = vertices();
        int j = (i + 1) % 3;
        int k = (i + 2) % 3;
        Point mj = midpoint(v[(j + 1) % 3], v[(j + 2) % 3]);
        Point mk = midpoint(v[(k + 1) % 3], v[(k + 2) % 3]);
        return {mj, mk};
    }

    double midlineLength(int i) const {
        check(i);
        return sides_[i] / 2.0;
    }

    virtual double inradius() const {
        return area() / (perimeter() / 2.0);
    }

    virtual double circumradius() const {
        return sides_[0] * sides_[1] * sides_[2] / (4.0 * area());
    }

    virtual std::string name() const = 0;

    virtual std::array<Point, 3> vertices() const = 0;

protected:
    explicit Triangle(std::array<double, 3> sides) : sides_(sides) {
        for (double s : sides_) {
            if (!(s > 0.0)) {
                throw std::invalid_argument("Сторони трикутника мають бути додатними");
            }
        }
        if (sides_[0] + sides_[1] <= sides_[2] || sides_[0] + sides_[2] <= sides_[1]
            || sides_[1] + sides_[2] <= sides_[0]) {
            throw std::invalid_argument("Порушено нерівність трикутника");
        }
    }

    static std::array<Point, 3> placeBySides(const std::array<double, 3>& s) {
        double a = s[0];
        double b = s[1];
        double c = s[2];
        double x = (b * b + c * c - a * a) / (2.0 * c);
        double y = std::sqrt(b * b - x * x);
        return {Point{0.0, 0.0}, Point{c, 0.0}, Point{x, y}};
    }

    static Point midpoint(Point p, Point q) {
        return Point{(p.x + q.x) / 2.0, (p.y + q.y) / 2.0};
    }

    std::array<double, 3> sides_;

private:
    void check(int i) const {
        if (i < 0 || i > 2) {
            throw std::out_of_range("Індекс сторони має бути 0, 1 або 2");
        }
    }
};

class TriangleByVertices : public Triangle {
public:
    TriangleByVertices(Point a, Point b, Point c)
        : Triangle(sidesOf(a, b, c)), v_{a, b, c} {
        if (std::fabs(cross(a, b, c)) < 1e-12) {
            throw std::invalid_argument("Вершини лежать на одній прямій");
        }
    }

    std::array<Point, 3> vertices() const override { return v_; }
    std::string name() const override { return "трикутник за трьома вершинами"; }

private:
    static std::array<double, 3> sidesOf(Point a, Point b, Point c) {
        return {dist(b, c), dist(c, a), dist(a, b)};
    }
    static double dist(Point p, Point q) {
        return std::hypot(p.x - q.x, p.y - q.y);
    }
    static double cross(Point a, Point b, Point c) {
        return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    }
    std::array<Point, 3> v_;
};

class TriangleBySides : public Triangle {
public:
    TriangleBySides(double a, double b, double c) : Triangle({a, b, c}) {}

    std::array<Point, 3> vertices() const override { return placeBySides(sides_); }
    std::string name() const override { return "трикутник за трьома сторонами"; }
};

class TriangleByMedians : public Triangle {
public:
    TriangleByMedians(double ma, double mb, double mc)
        : Triangle(sidesFromMedians(ma, mb, mc)), medians_{ma, mb, mc} {}

    std::array<Point, 3> vertices() const override { return placeBySides(sides_); }
    std::string name() const override { return "трикутник за трьома медіанами"; }
    double medianBase(int i) const { return medians_[i]; }

private:
    static std::array<double, 3> sidesFromMedians(double ma, double mb, double mc) {
        if (!(ma > 0.0 && mb > 0.0 && mc > 0.0)) {
            throw std::invalid_argument("Медіани мають бути додатними");
        }
        double a = (2.0 / 3.0) * std::sqrt(2.0 * mb * mb + 2.0 * mc * mc - ma * ma);
        double b = (2.0 / 3.0) * std::sqrt(2.0 * ma * ma + 2.0 * mc * mc - mb * mb);
        double c = (2.0 / 3.0) * std::sqrt(2.0 * ma * ma + 2.0 * mb * mb - mc * mc);
        return {a, b, c};
    }
    std::array<double, 3> medians_;
};

class RightTriangle : public TriangleBySides {
public:
    RightTriangle(double a, double b, double c) : TriangleBySides(a, b, c) {
        double hyp = hypotenuse();
        double legsSquared = side(0) * side(0) + side(1) * side(1) + side(2) * side(2) - hyp * hyp;
        if (std::fabs(legsSquared - hyp * hyp) > 1e-9) {
            throw std::invalid_argument("Сторони не утворюють прямокутний трикутник (a² + b² ≠ c²)");
        }
    }

    double hypotenuse() const { return std::max(side(0), std::max(side(1), side(2))); }

    double inradius() const override {
        return (perimeter() - 2.0 * hypotenuse()) / 2.0;
    }

    double circumradius() const override { return hypotenuse() / 2.0; }

    std::string name() const override { return "прямокутний трикутник"; }
};

void printTriangle(const Triangle& t) {
    std::cout << std::fixed << std::setprecision(4);
    std::cout << t.name() << ":\n";
    std::cout << "  сторони: " << t.side(0) << ", " << t.side(1) << ", " << t.side(2) << "\n";
    std::cout << "  периметр: " << t.perimeter() << ", площа: " << t.area() << "\n";
    std::cout << "  медіани: " << t.median(0) << ", " << t.median(1) << ", " << t.median(2) << "\n";
    for (int i = 0; i < 3; ++i) {
        auto m = t.midline(i);
        std::cout << "  середня лінія паралельна стороні " << i << ": довжина " << t.midlineLength(i)
                  << ", кінці (" << m[0].x << ", " << m[0].y << ") і (" << m[1].x << ", " << m[1].y << ")\n";
    }
    std::cout << "  радіус вписаного кола: " << t.inradius()
              << ", радіус описаного кола: " << t.circumradius() << "\n";
}

int main() {
    std::cout << "Лабораторна робота № 10, поліморфізм: ієрархія трикутників\n\n";

    std::cout << "--- Завдання 1: абстрактний клас і дві реалізації ---\n";
    TriangleByVertices byVertices(Point{0, 0}, Point{4, 0}, Point{1, 3});
    TriangleBySides bySides(3, 4, 5);
    printTriangle(byVertices);
    printTriangle(bySides);

    std::cout << "\n--- Завдання 2: конструктор за трьома медіанами ---\n";
    TriangleByMedians byMedians(3.0, 3.0, 3.0);
    printTriangle(byMedians);
    std::cout << "  (сторони з медіан 3,3,3 — рівносторонній трикутник)\n";

    std::cout << "\n--- Завдання 4: прямокутний трикутник ---\n";
    RightTriangle right(3, 4, 5);
    printTriangle(right);
    std::cout << "  гіпотенуза: " << right.hypotenuse() << "\n";

    std::cout << "\n--- Поліморфізм: виклик через вказівник на абстрактний клас ---\n";
    std::vector<std::unique_ptr<Triangle>> all;
    all.push_back(std::make_unique<TriangleByVertices>(Point{0, 0}, Point{4, 0}, Point{1, 3}));
    all.push_back(std::make_unique<TriangleBySides>(3, 4, 5));
    all.push_back(std::make_unique<TriangleByMedians>(3.0, 3.0, 3.0));
    all.push_back(std::make_unique<RightTriangle>(3, 4, 5));
    for (const auto& t : all) {
        std::cout << std::left << std::setw(34) << t->name()
                  << " радіус вписаного: " << t->inradius()
                  << ", описаного: " << t->circumradius() << "\n";
    }

    std::cout << "\n--- Перевірка винятків ---\n";
    try {
        TriangleBySides bad(1, 2, 10);
        std::cout << "не очікувалося\n";
    } catch (const std::invalid_argument& e) {
        std::cout << "перехоплено: " << e.what() << "\n";
    }
    try {
        TriangleByVertices line(Point{0, 0}, Point{1, 1}, Point{2, 2});
        std::cout << "не очікувалося\n";
    } catch (const std::invalid_argument& e) {
        std::cout << "перехоплено: " << e.what() << "\n";
    }
    try {
        RightTriangle notRight(3, 4, 6);
        std::cout << "не очікувалося\n";
    } catch (const std::invalid_argument& e) {
        std::cout << "перехоплено: " << e.what() << "\n";
    }
    return 0;
}
